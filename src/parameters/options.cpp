#include "options.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>

#include "../base/text.h"

static u32 choose_option(const char *parameter, const char *text, const char *const *names, u64 count, const char *also)
{
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(text, names[i]))
        {
            return (u32)i;
        }
    }
    fail("%s must be %s%s", parameter, also, names_text(names, count, "or").chars);
    return {};
}

// fails on an unknown name or one given twice
static OptionList choose_list(const char *parameter, const TextList *given, const char *const *names, u64 count)
{
    assert(count <= max_option_values);
    OptionList list = {};
    for (u64 text_index = 0; text_index < given->count; ++text_index)
    {
        const char *text = given->texts[text_index];
        u32 value = (u32)count;
        for (u64 i = 0; i < count; ++i)
        {
            if (same_text(text, names[i]))
            {
                value = (u32)i;
            }
        }
        if (value == count)
        {
            fail("%s: %s is not one of %s", parameter, text, names_text(names, count, "and/or").chars);
            return {};
        }
        if (has_option(&list, value))
        {
            fail("%s: %s given more than once", parameter, text);
            return {};
        }
        list.values[list.count++] = value; // each value once: room for all
    }
    return list;
}
