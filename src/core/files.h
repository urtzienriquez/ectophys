// Reading a whole file into memory, in large blocks.

#ifndef ECTOPHYS_CORE_FILES_H
#define ECTOPHYS_CORE_FILES_H

#include "types.h"

#include <stdio.h>
#include <string.h>

#include "arena.h"
#include "text.h"

// the contents of a file, in the arena and ended by a 0, and in *size their length; false if it
// cannot be opened or read (a directory). Read in blocks to its end (a pipe has no size).
static bool read_entire_file(const char *path, Arena *arena, const char **contents, u64 *size)
{
    FILE *file = fopen(path, "rb");
    if (!file)
        return false;
    TextBuilder text = make_text_builder(arena);
    char block[1 << 16];
    u64 read = 0;
    while ((read = fread(block, 1, sizeof(block), file)) > 0)
        append_part(&text, block, read);
    const bool ok = !ferror(file);
    fclose(file);
    *contents = text.chars;
    *size = text.length;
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
