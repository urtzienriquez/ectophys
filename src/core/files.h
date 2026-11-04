// Reading a file: the whole of it, into memory, in large blocks. The readers of the
// model then go through it with pointers, line by line.

#ifndef ECTOPHYS_CORE_FILES_H
#define ECTOPHYS_CORE_FILES_H

#include "types.h"

#include <stdio.h>
#include <string>
#include <string.h>

// the contents of a file; false if it cannot be opened or read (a directory). Read in large
// blocks until its end, into memory reserved for its size when the size is known (not for a
// pipe)
static bool read_entire_file(const char *path, std::string *contents)
{
    FILE *file = fopen(path, "rb");
    if (!file)
        return false;
    const s64 size = fseek(file, 0, SEEK_END) == 0 ? ftell(file) : -1;
    rewind(file);
    contents->clear();
    if (size > 0 && size < ((s64)1 << 40))
        contents->reserve((u64)size);
    char block[1 << 16];
    u64 read = 0;
    while ((read = fread(block, 1, sizeof(block), file)) > 0)
        contents->append(block, read);
    const bool ok = !ferror(file);
    fclose(file);
    return ok;
}

// the end of the line that starts at `line` (its '\n', or the end of the text), and in *next
// the start of the line after it
static const char *end_of_line(const char *line, const char *text_end, const char **next)
{
    const char *end = (const char *)memchr(line, '\n', (u64)(text_end - line));
    if (!end)
        end = text_end;
    *next = end < text_end ? end + 1 : text_end;
    return end;
}

#endif
