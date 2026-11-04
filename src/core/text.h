// Text split into its items: the lists of the parameters, the fields of the environment
// table and of the parameter table.

#ifndef ECTOPHYS_CORE_TEXT_H
#define ECTOPHYS_CORE_TEXT_H

#include "types.h"

#include <string>
#include <vector>

// the items of text between the separators; a last item that is empty is dropped, so that
// "a,b," is a and b, and "" is no item
static std::vector<std::string> split_text(const char *text, char separator)
{
    std::vector<std::string> items;
    const char *start = text;
    for (const char *c = text;; ++c)
    {
        if (*c == separator || *c == 0)
        {
            if (*c == separator || c > start)
                items.push_back(std::string(start, c - start));
            if (*c == 0)
                break;
            start = c + 1;
        }
    }
    return items;
}

// the words of text, separated by spaces, tabs or line ends
static std::vector<std::string> split_words(const char *text)
{
    std::vector<std::string> words;
    const char *c = text;
    for (;;)
    {
        while (*c == ' ' || *c == '\t' || *c == '\n' || *c == '\r' || *c == '\v' || *c == '\f')
            ++c;
        if (*c == 0)
            break;
        const char *start = c;
        while (*c && !(*c == ' ' || *c == '\t' || *c == '\n' || *c == '\r' || *c == '\v' || *c == '\f'))
            ++c;
        words.push_back(std::string(start, c - start));
    }
    return words;
}

#endif
