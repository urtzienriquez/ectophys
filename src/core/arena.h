// An arena: one block of memory, given out in pieces from its start, all freed together. A
// function that needs scratch memory for a while takes it with begin_temporary_memory(),
// pushes its arrays, and gives it all back with end_temporary_memory(); nothing is freed
// piece by piece, and nothing is allocated after the arena is made.
//
//   Arena scratch = make_arena(bytes);
//   TemporaryMemory temporary = begin_temporary_memory(&scratch);
//   f64 *values = push_array(&scratch, f64, n);
//   ...
//   end_temporary_memory(temporary);
//
// The block is a std::vector, so an arena frees itself (and a struct that holds one can be
// copied, block included). Pointers into it are valid until the temporary memory they were
// pushed in ends, or the arena is copied or destroyed.

#ifndef ECTOPHYS_CORE_ARENA_H
#define ECTOPHYS_CORE_ARENA_H

#include "types.h"

#include <assert.h>
#include <vector>

struct Arena
{
    std::vector<u8> block;
    u64 used;
};

struct TemporaryMemory
{
    Arena *arena;
    u64 used;
};

// pieces start at multiples of 16 bytes, enough for any type of the model
const u64 arena_alignment = 16;

static Arena make_arena(u64 size)
{
    Arena arena = {};
    arena.block.resize(size + arena_alignment);
    return arena;
}

// size bytes from the arena, aligned; the arena must have room (it is sized when it is made)
static void *push_size(Arena *arena, u64 size)
{
    u8 *base = arena->block.data();
    const u64 misalignment = ((u64)(base + arena->used)) % arena_alignment;
    const u64 start = arena->used + (misalignment ? arena_alignment - misalignment : 0);
    assert(start + size <= arena->block.size());
    arena->used = start + size;
    return base + start;
}
#define push_array(arena, type, count) ((type *)push_size((arena), sizeof(type) * (count)))

// makes room for at least size bytes, when nothing is pushed (the block may move)
static void reserve_arena(Arena *arena, u64 size)
{
    assert(arena->used == 0);
    if (arena->block.size() < size + arena_alignment)
        arena->block.resize(size + arena_alignment);
}

static TemporaryMemory begin_temporary_memory(Arena *arena)
{
    TemporaryMemory temporary = {arena, arena->used};
    return temporary;
}

static void end_temporary_memory(TemporaryMemory temporary)
{
    assert(temporary.arena->used >= temporary.used);
    temporary.arena->used = temporary.used;
}

#endif
