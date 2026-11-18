#include "options.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>

#include "../base/text.h"

static u32 option_of_text(const char *parameter, const char *text, const char *const *names, u64 count,
                          const char *also)
{
    const u64 chosen = index_of_name(text, names, count);
    if (chosen == count)
    {
        fail("%s must be %s%s", parameter, also, names_text(names, count, "or").chars);
        return {};
    }
    return (u32)chosen;
}

static OptionList options_of_texts(const char *parameter, const TextArray *given, const char *const *names, u64 count)
{
    assert(count <= max_option_values);
    OptionList list = {};
    for (u64 text_index = 0; text_index < given->count; ++text_index)
    {
        const char *text = given->texts[text_index];
        const u32 value = (u32)index_of_name(text, names, count);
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
