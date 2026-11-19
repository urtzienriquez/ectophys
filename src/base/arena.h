// An arena: memory given out in pieces from blocks taken with malloc, given back all together.
// Whoever makes an arena frees it once, at the end of what it is for (a call, a run). Memory for
// a while is temporary memory:
//
//   Arena arena = {};                                  // no block until the first push
//   TemporaryMemory temporary = begin_temporary_memory(&arena);
//   f64 *values = push_array(&arena, f64, n);
//   ...
//   end_temporary_memory(temporary);
//   free_arena(&arena);
//
// Pieces never move: a pointer is valid until its temporary memory ends or the arena is freed.
// An arena is not copied (the copy would share its blocks). With the address sanitizer
// (./build.sh debug) the memory between pieces, given back or not yet given is poisoned, so a
// read past a piece or into memory given back is reported.

#ifndef ECTOPHYS_BASE_ARENA_H
#define ECTOPHYS_BASE_ARENA_H

#include "types.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

#if defined(__SANITIZE_ADDRESS__)
#include <sanitizer/asan_interface.h>
#define poison_memory(address, size) ASAN_POISON_MEMORY_REGION((address), (size))
#define unpoison_memory(address, size) ASAN_UNPOISON_MEMORY_REGION((address), (size))
const u64 arena_gap = 16; // poisoned bytes after each piece
#else
#define poison_memory(address, size) ((void)(address), (void)(size))
#define unpoison_memory(address, size) ((void)(address), (void)(size))
const u64 arena_gap = 0;
#endif

// a block: this header, then its memory
struct ArenaBlock
{
    ArenaBlock *previous;
    u64 size; // of the memory after the header
};

struct Arena
{
    ArenaBlock *block; // the last block taken (0: none yet)
    u64 used;          // of the last block
};

struct TemporaryMemory
{
    Arena *arena;
    ArenaBlock *block;
    u64 used;
};

// pieces start at multiples of 16 bytes, enough for any type of the model
const u64 arena_alignment = 16;
// a new block is at least 1 MiB (a run's arrays fit in a few)
const u64 arena_block_size = (u64)1 << 20;

static u8 *block_memory(ArenaBlock *block)
{
    return (u8 *)block + sizeof(ArenaBlock);
}

// size bytes from the arena, aligned (a new block when the last one has no room)
static void *push_size(Arena *arena, u64 size)
{
    if (arena->block)
    {
        const u64 address = (u64)(block_memory(arena->block) + arena->used);
        const u64 start = arena->used + (arena_alignment - address % arena_alignment) % arena_alignment;
        if (start + size + arena_gap <= arena->block->size)
        {
            arena->used = start + size + arena_gap;
            unpoison_memory(block_memory(arena->block) + start, size);
            return block_memory(arena->block) + start;
        }
    }
    const u64 block_size = maximum(size + arena_alignment + arena_gap, arena_block_size);
    ArenaBlock *block = (ArenaBlock *)malloc(sizeof(ArenaBlock) + block_size);
    if (!block)
    {
        abort(); // out of memory: nothing the model can do
    }
    block->previous = arena->block;
    block->size = block_size;
    arena->block = block;
    poison_memory(block_memory(block), block_size);
    const u64 address = (u64)block_memory(block);
    const u64 start = (arena_alignment - address % arena_alignment) % arena_alignment;
    arena->used = start + size + arena_gap;
    unpoison_memory(block_memory(block) + start, size);
    return block_memory(block) + start;
}
#define push_array(arena, type, count) ((type *)push_size((arena), sizeof(type) * (count)))

static TemporaryMemory begin_temporary_memory(Arena *arena)
{
    TemporaryMemory temporary = {arena, arena->block, arena->used};
    return temporary;
}

// gives back what was pushed since begin_temporary_memory(), blocks taken since included
static void end_temporary_memory(TemporaryMemory temporary)
{
    Arena *arena = temporary.arena;
    while (arena->block != temporary.block)
    {
        ArenaBlock *previous = arena->block->previous;
        free(arena->block);
        arena->block = previous;
    }
    arena->used = temporary.used;
    if (arena->block)
    {
        poison_memory(block_memory(arena->block) + arena->used, arena->block->size - arena->used);
    }
}

// A list of numbers that grows in an arena: when it is full, its values move to an array twice
// as long (the old one stays in the arena, unused, until the arena is freed). No temporary
// memory may be taken in that arena while the list grows (its end would free the new array).
struct F64List
{
    f64 *numbers;
    u64 count;
    u64 capacity;
};
static void append(Arena *arena, F64List *list, f64 value)
{
    if (list->count == list->capacity)
    {
        const u64 capacity = maximum(2 * list->capacity, (u64)1024);
        f64 *numbers = push_array(arena, f64, capacity);
        if (list->count)
        {
            memcpy(numbers, list->numbers, list->count * sizeof(f64));
        }
        poison_memory(list->numbers, list->capacity * sizeof(f64)); // the old array, unused
        list->numbers = numbers;
        list->capacity = capacity;
    }
    list->numbers[list->count++] = value;
}

// count values copied into the arena
inline F64Array copy_numbers(Arena *arena, const f64 *values, u64 count)
{
    f64 *copy = push_array(arena, f64, count);
    if (count)
    {
        memcpy(copy, values, count * sizeof(f64));
    }
    F64Array numbers = {copy, count};
    return numbers;
}

static void free_arena(Arena *arena)
{
    while (arena->block)
    {
        ArenaBlock *previous = arena->block->previous;
        free(arena->block);
        arena->block = previous;
    }
    arena->used = 0;
}

#endif
