#include "body_states.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <ctype.h>
#include <stdio.h>
#include <string.h>

static f64 body_state_number(const char *state, const char *field, const char *value)
{
    f64 number = 0.0;
    if (!read_decimal(value, false, &number))
    {
        fail("body_states: %s: %s must be a number, not %s", state, field, value);
        return {};
    }
    return number;
}

static bool body_state_unchanged(const BodyState *state)
{
    return isnan(state->exposed) && state->contact == 1.0 && isnan(state->silhouette) &&
           isnan(state->solar_absorptivity) && isnan(state->skin_resistance_s_m) && isnan(state->skin_wet_fraction);
}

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
        if (same_text(field, "exposed"))
        {
            state.exposed = body_state_number(state.name, field, value);
            if (!(state.exposed > 0.0))
            {
                fail("body_states: %s: exposed must be positive", state.name);
                return {};
            }
        }
        else if (same_text(field, "contact"))
        {
            state.contact = body_state_number(state.name, field, value);
            if (!(state.contact >= 0.0))
            {
                fail("body_states: %s: contact must be at least 0", state.name);
                return {};
            }
        }
        else if (same_text(field, "silhouette"))
        {
            state.silhouette = body_state_number(state.name, field, value);
            if (!(state.silhouette > 0.0))
            {
                fail("body_states: %s: silhouette must be positive", state.name);
                return {};
            }
        }
        else if (same_text(field, "solar_absorptivity"))
        {
            state.solar_absorptivity = body_state_number(state.name, field, value);
            if (!(state.solar_absorptivity >= 0.0 && state.solar_absorptivity <= 1.0))
            {
                fail("body_states: %s: solar_absorptivity must be between 0 and 1", state.name);
                return {};
            }
        }
        else if (same_text(field, "skin_resistance_s_m"))
        {
            state.skin_resistance_s_m = body_state_number(state.name, field, value);
            if (!(state.skin_resistance_s_m >= 0.0))
            {
                fail("body_states: %s: skin_resistance_s_m must be at least 0", state.name);
                return {};
            }
        }
        else if (same_text(field, "skin_wet_fraction"))
        {
            state.skin_wet_fraction = body_state_number(state.name, field, value);
            if (!(state.skin_wet_fraction >= 0.0 && state.skin_wet_fraction <= 1.0))
            {
                fail("body_states: %s: skin_wet_fraction must be between 0 and 1", state.name);
                return {};
            }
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

static u64 read_body_states(const Parameters *pars, BodyState *states, u64 *default_index, u64 *pressed_index)
{
    u64 count = 0;
    // usual, those of body_states, and pressed (contact x 1.2, NicheMapR) unless defined
    BodyState usual = default_body_state();
    copy_name(usual.name, max_name_size, "usual");
    states[count++] = usual;
    for (u64 text_index = 0; text_index < pars->body_states.count; ++text_index)
    {
        const char *text = pars->body_states.texts[text_index];
        const BodyState state = parse_body_state(text);
        if (same_text(state.name, "usual"))
        {
            fail("body_states: usual is the body without changes, and cannot be defined");
            return 0;
        }
        for (u64 other_index = 0; other_index < count; ++other_index)
        {
            const BodyState *other = &states[other_index];
            if (same_text(other->name, state.name))
            {
                fail("body_states: %s is defined twice", state.name);
                return 0;
            }
        }
        // room for usual, the states given and pressed
        if (count + 1 >= max_body_states)
        {
            fail("body_states: at most %d states", (s32)max_body_states - 2);
            return 0;
        }
        states[count++] = state;
    }
    *pressed_index = count;
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(states[i].name, "pressed"))
        {
            *pressed_index = i;
        }
    }
    if (*pressed_index == count)
    {
        BodyState pressed = default_body_state();
        copy_name(pressed.name, max_name_size, "pressed");
        pressed.contact = 1.2;
        states[count++] = pressed;
    }
    *default_index = count;
    LongText names = {};
    u64 used = 0;
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(states[i].name, pars->body_state))
        {
            *default_index = i;
        }
        if (used < sizeof(names.chars))
        {
            used += (u64)maximum(
                snprintf(names.chars + used, sizeof(names.chars) - used, "%s%s", i ? ", " : "", states[i].name), 0);
        }
    }
    if (*default_index == count)
    {
        fail("body_state: %s is not one of the body states (%s)", pars->body_state, names.chars);
        return 0;
    }
    return count;
}
