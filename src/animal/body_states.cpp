#include "body_states.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <ctype.h>
#include <stdio.h>
#include <string.h>

#include "../base/numbers.h"

static bool body_state_unchanged(const BodyState *state)
{
    return isnan(state->exposed) && state->contact == 1.0 && isnan(state->silhouette) &&
           isnan(state->solar_absorptivity) && isnan(state->skin_resistance_s_m) && isnan(state->skin_wet_fraction);
}

// the factors and values a body state may give, each from 0 (or above it) to highest
struct BodyStateField
{
    const char *name;
    f64 BodyState::*member;
    bool zero_allowed;
    f64 highest;
};
const BodyStateField body_state_fields[] = {
    {"exposed", &BodyState::exposed, false, INFINITY},
    {"contact", &BodyState::contact, true, INFINITY},
    {"silhouette", &BodyState::silhouette, false, INFINITY},
    {"solar_absorptivity", &BodyState::solar_absorptivity, true, 1.0},
    {"skin_resistance_s_m", &BodyState::skin_resistance_s_m, true, INFINITY},
    {"skin_wet_fraction", &BodyState::skin_wet_fraction, true, 1.0},
};

// Fails naming the field that is wrong.
static BodyState parse_body_state(const char *text)
{
    // the words, in place (a name and at most a field=value of each field of BodyState)
    char words[8][128];
    u64 word_count = 0;
    for (const char *at = text; *at;)
    {
        while (is_space(*at))
        {
            ++at;
        }
        if (!*at)
        {
            break;
        }
        const char *start = at;
        while (*at && !is_space(*at))
        {
            ++at;
        }
        const u64 length = (u64)(at - start);
        if (word_count == array_count(words) || length >= sizeof(words[0]))
        {
            fail("body_states: too many or too long words in %s", text);
            return {};
        }
        memcpy(words[word_count], start, length);
        words[word_count++][length] = 0;
    }
    BodyState state = default_body_state();
    if (word_count == 0)
    {
        fail("body_states: a body state without a name");
        return {};
    }
    if (!copy_name(state.name, max_name_size, words[0]))
    {
        fail("body_states: the name of %s is longer than %d characters", text, (s32)max_name_size - 1);
        return {};
    }
    // a name is a word: a letter, then letters, digits and _
    bool is_word = isalpha((u8)state.name[0]) != 0;
    for (const char *c = state.name; is_word && *c; ++c)
    {
        is_word = isalnum((u8)*c) || *c == '_';
    }
    if (!is_word)
    {
        fail("body_states: %s must start with the name of the state, a word of letters, digits and _ "
             "(the first a letter)",
             text);
        return {};
    }
    for (u64 word_index = 1; word_index < word_count; ++word_index)
    {
        char *word = words[word_index];
        const char *equals = strchr(word, '=');
        if (!equals || equals == word || equals[1] == 0)
        {
            fail("body_states: %s: %s is not field=value", state.name, word);
            return {};
        }
        const char *field = word, *value = equals + 1;
        word[equals - word] = 0; // the field ends at the =
        u64 f = 0;
        while (f < array_count(body_state_fields) && !same_text(field, body_state_fields[f].name))
        {
            ++f;
        }
        if (f < array_count(body_state_fields))
        {
            const BodyStateField *rule = &body_state_fields[f];
            f64 number = 0.0;
            if (!parse_decimal(value, false, &number))
            {
                fail("body_states: %s: %s must be a number, not %s", state.name, field, value);
                return {};
            }
            if (!((rule->zero_allowed ? number >= 0.0 : number > 0.0) && number <= rule->highest))
            {
                fail("body_states: %s: %s must be %s", state.name, field,
                     rule->highest == 1.0 ? "between 0 and 1"
                     : rule->zero_allowed ? "at least 0"
                                          : "positive");
                return {};
            }
            state.*rule->member = number;
        }
        else if (same_text(field, "when"))
        {
            // the needs joined by +, split in place in the word
            for (char *need = word + (value - word); need;)
            {
                char *plus = strchr(need, '+');
                if (plus)
                {
                    *plus = 0;
                }
                if (same_text(need, "hot"))
                {
                    state.when_hot = true;
                }
                else if (same_text(need, "cold"))
                {
                    state.when_cold = true;
                }
                else if (same_text(need, "dry"))
                {
                    state.when_dry = true;
                }
                else
                {
                    fail("body_states: %s: when must be hot, cold and/or dry joined by +, not %s", state.name, need);
                    return {};
                }
                need = plus ? plus + 1 : 0;
            }
        }
        else
        {
            fail("body_states: %s: %s is not one of exposed, contact, silhouette, solar_absorptivity, "
                 "skin_resistance_s_m, skin_wet_fraction and when",
                 state.name, field);
            return {};
        }
    }
    return state;
}

// the index of the body state of the name (states->count: none)
static u64 find_body_state(const BodyStates *states, const char *name)
{
    for (u64 i = 0; i < states->count; ++i)
    {
        if (same_text(states->states[i].name, name))
        {
            return i;
        }
    }
    return states->count;
}

static BodyStates read_body_states(const Parameters *pars)
{
    BodyStates read = {};
    // usual, those of body_states, and pressed (contact x 1.2, NicheMapR) unless defined
    BodyState usual = default_body_state();
    copy_name(usual.name, max_name_size, "usual");
    read.states[read.count++] = usual;
    for (u64 text_index = 0; text_index < pars->body_states.count; ++text_index)
    {
        const BodyState state = parse_body_state(pars->body_states.texts[text_index]);
        if (failed())
        {
            return {};
        }
        if (same_text(state.name, "usual"))
        {
            fail("body_states: usual is the body without changes, and cannot be defined");
            return {};
        }
        if (find_body_state(&read, state.name) < read.count)
        {
            fail("body_states: %s is defined twice", state.name);
            return {};
        }
        // room for usual, the states given and pressed
        if (read.count + 1 >= max_body_states)
        {
            fail("body_states: at most %d states", (s32)max_body_states - 2);
            return {};
        }
        read.states[read.count++] = state;
    }
    read.pressed_index = find_body_state(&read, "pressed");
    if (read.pressed_index == read.count)
    {
        BodyState pressed = default_body_state();
        copy_name(pressed.name, max_name_size, "pressed");
        pressed.contact = 1.2;
        read.states[read.count++] = pressed;
    }
    read.usual_index = find_body_state(&read, pars->body_state);
    if (read.usual_index == read.count)
    {
        LongText names = {};
        for (u64 i = 0; i < read.count; ++i)
        {
            append_long_text(&names, "%s%s", i ? ", " : "", read.states[i].name);
        }
        fail("body_state: %s is not one of the body states (%s)", pars->body_state, names.chars);
        return {};
    }
    return read;
}
