// Files: reading a whole file and its lines, paths, buffered writing.

#ifndef ECTOPHYS_BASE_FILES_H
#define ECTOPHYS_BASE_FILES_H

// Zero-terminated contents in the arena; false if it cannot be opened or read. A leading UTF-8 byte
// order mark (written by spreadsheets) is skipped.
static bool read_entire_file(const char *path, Arena *arena, const char **contents, u64 *size)
{
    FILE *file = fopen(path, "rb");
    if (!file)
    {
        return false;
    }
    const char *chars = 0;
    u64 length = 0;
    bool ok = false;
    struct stat status = {};
    if (fstat(fileno(file), &status) == 0 && S_ISREG(status.st_mode))
    {
        char *whole = push_array(arena, char, (u64)status.st_size + 1);
        length = fread(whole, 1, (u64)status.st_size, file);
        whole[length] = 0;
        chars = whole;
        ok = length == (u64)status.st_size && !ferror(file);
    }
    else
    {
        TextBuilder text = make_text_builder(arena);
        char block[1 << 16];
        u64 read = 0;
        while ((read = fread(block, 1, sizeof(block), file)) > 0)
        {
            append_part(&text, block, read);
        }
        chars = text.chars;
        length = text.length;
        ok = !ferror(file);
    }
    fclose(file);
    const u64 mark = length >= 3 && memcmp(chars, "\xEF\xBB\xBF", 3) == 0 ? 3 : 0;
    *contents = chars + mark;
    *size = length - mark;
    return ok;
}

// returns the line's '\n' (or text_end); *next is the start of the following line
static const char *end_of_line(const char *line, const char *text_end, const char **next)
{
    const char *end = (const char *)memchr(line, '\n', (u64)(text_end - line));
    if (!end)
    {
        end = text_end;
    }
    *next = end < text_end ? end + 1 : text_end;
    return end;
}

// Non-blank lines of a text file, without "#" comments and outer whitespace.
struct ContentLine
{
    const char *text;
    s32 number; // line number in the file
};
struct ContentLines
{
    ContentLine *lines;
    u64 count;
};
// false if the file cannot be opened or read
static bool read_content_lines(const char *path, Arena *arena, ContentLines *lines)
{
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(path, arena, &text, &size))
    {
        return false;
    }
    u64 most = 1;
    for (u64 i = 0; i < size; ++i)
    {
        most += text[i] == '\n';
    }
    *lines = {push_array(arena, ContentLine, most), 0};
    const char *at = text, *const text_end = text + size;
    for (s32 number = 1; at < text_end; ++number)
    {
        const char *start = at;
        const char *end = end_of_line(start, text_end, &at);
        char *line = (char *)copy_part(arena, start, (u64)(end - start));
        char *comment = strchr(line, '#');
        if (comment)
        {
            *comment = 0;
        }
        const char *content = trimmed(arena, line);
        if (content[0])
        {
            lines->lines[lines->count++] = {content, number};
        }
    }
    return true;
}

// ---- paths ----

static const char *path_in_folder(const char *folder, const char *file, Arena *arena)
{
    TextBuilder path = make_text_builder(arena);
    append_format(&path, "%s/%s", folder, file);
    return path.chars;
}

// a path read from a file is relative to that file's folder; absolute paths (also Windows C:/...)
// are returned as they are; either slash separates folders
static const char *path_beside(const char *file_path, const char *path, Arena *arena)
{
    const char *slash = strrchr(file_path, '/'), *backslash = strrchr(file_path, '\\');
    slash = backslash && (!slash || backslash > slash) ? backslash : slash;
    const bool absolute = path[0] == '/' || path[0] == '\\' || (path[0] && path[1] == ':');
    if (absolute || !slash)
    {
        return path;
    }
    TextBuilder beside = make_text_builder(arena);
    append_format(&beside, "%.*s/%s", (s32)(slash - file_path), file_path, path);
    return beside.chars;
}

static bool can_open_file(const char *path)
{
    FILE *file = fopen(path, "rb");
    if (!file)
    {
        return false;
    }
    fclose(file);
    return true;
}

// ---- writing ----

struct FileWriter
{
    FILE *file;
    char *chars;
    u64 length, capacity;
};

// 256 KiB buffer (stays in cache)
static bool begin_file_writer(FileWriter *out, const char *path, Arena *arena)
{
    const u64 capacity = (u64)256 << 10;
    *out = {fopen(path, "wb"), 0, 0, capacity};
    if (!out->file)
    {
        return false;
    }
    out->chars = push_array(arena, char, capacity);
    return true;
}

static void write_buffer_out(FileWriter *out)
{
    fwrite(out->chars, 1, out->length, out->file);
    out->length = 0;
}

static void write_part(FileWriter *out, const char *part, u64 length)
{
    if (out->length + length > out->capacity)
    {
        write_buffer_out(out);
    }
    if (length > out->capacity)
    {
        fwrite(part, 1, length, out->file);
        return;
    }
    memcpy(out->chars + out->length, part, length);
    out->length += length;
}

static void write_text(FileWriter *out, const char *text)
{
    write_part(out, text, strlen(text));
}

// false if anything could not be written (full disk or quota), so no file is silently cut short
static bool end_file_writer(FileWriter *out)
{
    write_buffer_out(out);
    const bool written = !ferror(out->file);
    return fclose(out->file) == 0 && written;
}

static bool write_entire_file(const char *path, const char *text)
{
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        return false;
    }
    fwrite(text, 1, strlen(text), file);
    const bool written = !ferror(file);
    return fclose(file) == 0 && written;
}

#endif
