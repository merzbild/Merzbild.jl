using TOML

"""
    Particle{D}

A structure to store information about a single particle with a D-dimensional position vector.

# Fields
* `w`: the computational weight of the particle
* `v`: the 3-dimensional velocity vector of the particle
* `x`: the D-dimensional position of the particle
"""
mutable struct Particle{D}
    w::Float64
    v::SVector{3,Float64}
    x::SVector{D,Float64}

    # Backward compatible constructors
    Particle{D}(w::Float64, v::SVector{3,Float64}, x::SVector{D,Float64}) where D = new{D}(w, v, x)
    Particle(w::Float64, v::SVector{3,Float64}, x::SVector{3,Float64}) = new{3}(w, v, x)
    # Constructor for Vector{Float64} - convert to SVector{3,Float64}
    Particle(w::Float64, v::Vector{Float64}, x::Vector{Float64}) = new{3}(w, SVector{3,Float64}(v), SVector{3,Float64}(x))
end

"""
    Species

A structure to store information about a chemical species.

# Fields
* `name`: the name of the species
* `mass`: the molecular mass of the species
* `charge`: the charge of the species in terms of elementary charge (i.e. 1, -1, etc.)
* `charge_div_mass`: the charge of the species divided by its mass, C/kg
"""
struct Species
    name::String
    mass::Float64
    charge::Float64  # in terms of elemenary charge
    charge_div_mass::Float64  # q/m, C/kg
end

"""
    ParticleIndexer

The structure used to index particles of a given species in a given cell.
It is assumed that the particle indices are contiguous; they may be split
across two groups of contiguous indices.

# Fields
* `n_local`: the number of particles in the cell
* `start1`: the first index in the first group of particle indices
* `end1`: the last index in the first group of particle indices
* `n_group1`: the number of particles in the first group (`n_group1 = end1 - start1 + 1`)
* `start2`: the first index in the second group of particle indices, if no particles are present
    in the group, it should be <= 0
* `end2`: the last index in the second group of particle indices
* `n_group2`: the number of particles in the second group (`n_group2 = end2 - start2 + 1`,
    unless no particles are present in the second group)
"""
mutable struct ParticleIndexer
    n_local::Int64

    start1::Int64  
    end1::Int64
    n_group1::Int64  # = end1 - start1 + 1

    start2::Int64
    end2::Int64
    n_group2::Int64  # = end2 - start2 + 1
end

"""
    ParticleIndexer(n_particles)

Create a ParticleIndexer given a number of particles. All
particles are in group 1, with indices starting from 1.

# Positional arguments
* `n_particles`: the number of particles
"""
ParticleIndexer(n_particles) = ParticleIndexer(n_particles, 1, n_particles, n_particles, 0, -1, 0)

"""
    ParticleIndexer()

Create an empty ParticleIndexer. `end1` and `end2` are set to -1, the other fields are set to 0.
"""
ParticleIndexer() = ParticleIndexer(0, 0, -1, 0, 0, -1, 0)

"""
    ParticleIndexerArray

A structure to store an array of `ParticleIndexer` instances
for each species in each cell. It also stores information about the whether the ParticleIndexer instances for each species are "contiguous".
A set of ParticleIndexer instances (for a specific species) are "contiguous" if the following conditions are fulfilled
(assuming all cells contain particles and in all cells have both `n_group1>0` and `n_group2>0`, for a more
detailed explanation, one is referred to [the documentation on contiguous indexing](@ref "Contiguous indexing")):
* `pia.indexer[cell,species].end1 + 1 == pia.indexer[cell+1,species].start1`, `cell = 1,...,n_cells - 1`
* `pia.indexer[n_cells,species].end1 + 1 == pia.indexer[1,species].start2`
* `pia.indexer[cell,species].end2 + 1 == pia.indexer[cell+1,species].start2`, `cell = 1,...,n_cells - 1`

# Fields
* `n_cells`: number of cells being indexed
* `n_species`: number of species being indexed
* `indexer`: the array of size `(n_cells, n_species)` (number of grid cells * number of species in the simulation)
  storing the `ParticleIndexer` instances
* `n_total`: vector of length `n_species` storing the total number of particles of each species
* `contiguous`: vector of length `n_species` storing a boolean flag whether the ParticleIndexer instances for a species are "contiguous"
* `index_last`: vector of length `n_species` storing the last valid index in the particle array for each species
  (tracks the highest index used, allowing for non-contiguous indexing when particles are deleted from the middle)
"""
mutable struct ParticleIndexerArray
    n_cells::Int64
    n_species::Int64
    indexer::Array{ParticleIndexer,2}  # cells x species
    n_total::Vector{Int64}  # per-species
    contiguous::Vector{Bool}  # per-species
    index_last::Vector{Int64}  # per-species

    @doc """
        ParticleIndexerArray(indexer_arr::Array{ParticleIndexer,2}, n_total)

    Creates a `ParticleIndexerArray` from a 2-D array of `ParticleIndexer` instances.

    # Positional arguments
    * `indexer_arr`: the 2-D array of `ParticleIndexer` instances
    * `n_total`: the vector of the total number of particles of each species
    """
    function ParticleIndexerArray(indexer_arr::Array{ParticleIndexer,2}, n_total)
        return new(size(indexer_arr)[1], size(indexer_arr)[2], indexer_arr, n_total, [true for i in 1:length(n_total)], copy(n_total))
    end

    @doc """
        ParticleIndexerArray(n_cells::Integer, n_species::Integer)

    Create an empty `ParticleIndexerArray` given the number of cells and species

    # Positional arguments
    * `n_cells`: the number of grid cells
    * `n_species`: the number of species
    """
    function ParticleIndexerArray(n_cells::Integer, n_species::Integer)  # most generic version
        pia_indexer = Array{ParticleIndexer, 2}(undef, (n_cells, n_species))

        @inbounds for j in 1:n_species
            for i in 1:n_cells
                pia_indexer[i, j] = ParticleIndexer()
            end
        end
        return new(n_cells, n_species, pia_indexer, [0 for i in 1:n_species], [true for i in 1:n_species], [0 for i in 1:n_species])
    end
end

"""
    ParticleIndexerArray(n_particles::Integer)

Create a single-species/single-cell `ParticleIndexerArray` and set up the indexing for `n_particles` in group 1 in cell 1.

# Positional arguments
* `n_particles`: the number of particles (integer number)
"""
ParticleIndexerArray(n_particles::Integer) = ParticleIndexerArray(hcat(ParticleIndexer(n_particles)), [n_particles])

"""
    ParticleIndexerArray(n_particles::T) where T<:AbstractVector

Create a multi-species/single-cell `ParticleIndexerArray` and set up the indexing for `n_particles[species]` in group 1 in cell 1
for all `species`.

# Positional arguments
* `n_particles`: the number of particles of each species (vector-like)
"""
ParticleIndexerArray(n_particles::T) where T<:AbstractVector = ParticleIndexerArray(reshape([ParticleIndexer(np) for np in n_particles], 1, :),
                                                                                    copy(n_particles))
"""
    ParticleIndexerArray(grid, species_data::Array{Species})

Create an empty multi-species/multi-cell `ParticleIndexerArray`.

# Positional arguments
* `grid`: the simulation grid
* `species_data`: array of `Species` data for all of the species in the simulation
"""
ParticleIndexerArray(grid, species_data::Array{Species}) = ParticleIndexerArray(grid.n_cells, length(species_data))

"""
    ParticleVector{D}

The structure used to store particles, sort and keep track of particle indices, and keep track of unused particles.
The lengths of the `particles`, `index`, `cell`, and `buffer` vectors are all the same (and stay the same during
resizing of a `ParticleVector` instance). Only the first `nbuffer` elements of the `buffer` vector store
indices of the actually unused particles. `D` determines the dimension of the particles' position vectors.

Accessing `ParticleVector{D}[i]` will return a `Particle{D}` instance, with the actual particle returned being
`ParticleVector.particles[ParticleVector.index[i]]`.

# Fields
* `particles`: the vector of particles of a single species
* `index`: the vector of indices of the particles (these are sorted in grid sorting, not the particles themselves)
* `cell`: the vector storing information in which cell a particle is located (used in grid sorting routines)
* `buffer`: a last-in-first-out (LIFO) queue keeping track of pre-allocated but unused particles
* `nbuffer`: the number of elements in the buffer
"""
mutable struct ParticleVector{D}
    particles::Vector{Particle{D}}
    index::Vector{Int64}
    cell::Vector{Int64}
    buffer::Vector{Int64}  # LIFO queue to keep track which particles we can write to
    nbuffer::Int64  # length of buffer
end

"""
    ParticleVector{D}(np) where D

Create an empty `ParticleVector{D}` instance of length `np` (all vectors will have length `np`), filled with particles with weight 0, velocity 0, position 0.

# Positional arguments
* `np`: the length of the `ParticleVector{D}` instance to create
"""
function ParticleVector{D}(np::Integer) where D
    zero_pos = SVector{D,Float64}(ntuple(_ -> 0.0, Val(D)))
    zero_vel = SVector{3,Float64}(0.0, 0.0, 0.0)
    return ParticleVector{D}([Particle{D}(0.0, zero_vel, zero_pos) for _ in 1:np],
                              Vector{Int64}(1:np), zeros(Int64, np),
                              Vector{Int64}(np:-1:1), np)
end

"""
    ParticleVector(np)

Create an empty `ParticleVector{3}` instance of length `np` (all vectors will have length `np`), filled with particles with weight 0, velocity 0, position 0.

# Positional arguments
* `np`: the length of the `ParticleVector{3}` instance to create
"""
ParticleVector(np::Integer) = ParticleVector{3}(np)

"""
    Base.getindex(pv::ParticleVector{D}, i) where D

Returns the underlying particle in a `ParticleVector` instance with index `i`.

Is usually called as `ParticleVector[i]`.

# Positional arguments
* `pv`: `ParticleVector` instance
* `i`: the index of the particle to be selected
"""
@inline function Base.getindex(pv::ParticleVector{D}, i) where D
    @inbounds return pv.particles[pv.index[i]]
end

"""
    Base.setindex!(pv::ParticleVector{D}, p::Particle{D}, i::Integer) where D

Set the underlying particle in a `ParticleVector` instance with index `i` to a new particle.

Is usually called as `ParticleVector[i] = p`.

# Positional arguments
* `pv`: `ParticleVector` instance
* `p`: the `Particle` instance to write
* `i`: the index of the particle to be written to
"""
@inline function Base.setindex!(pv::ParticleVector{D}, p::Particle{D}, i::Integer) where D
    @inbounds pv.particles[pv.index[i]] = p
end

"""
    Base.length(pv::ParticleVector{D}) where D

Returns the length of a `ParticleVector` instance.

Is usually called as `length(ParticleVector)`.

# Positional arguments
* `pv`: `ParticleVector` instance
"""
@inline function Base.length(pv::ParticleVector{D}) where D
    return length(pv.particles)
end

"""
    Base.resize!(pv::ParticleVector{D}, n::Integer) where D

Resize a `ParticleVector` instance, taking care of the indices, buffer, and creating placeholder new particles
with weight 0, velocity 0, and position 0.

# Positional arguments
* `pv`: `ParticleVector` instance
* `n`: the new length of the `ParticleVector` instance (i.e. the length of all the vector fields of the instance)
"""
function Base.resize!(pv::ParticleVector{D}, n::Integer) where D
    old_len = length(pv.particles)
    resize!(pv.particles, n)
    resize!(pv.index, n)
    resize!(pv.cell, n)
    resize!(pv.buffer, n)
    n_diff = n - old_len

    zero_pos = SVector{D,Float64}(ntuple(_ -> 0.0, Val(D)))
    zero_vel = SVector{3,Float64}(0.0, 0.0, 0.0)
    @inbounds for i in old_len + 1:n
        pv.particles[i] = Particle{D}(0.0, zero_vel, zero_pos)
    end

    # fill with new indices
    # @inbounds pv.index[old_len + 1:n] = old_len + 1:n
    @inbounds @simd for i in old_len + 1:n
        pv.index[i] = i
    end

    # [1,2,3,(4,5,6,7)] -> [4,5,6,7,(1,2,3)]
    # move older particles to tail of buffer so that they get used up first
    # only the active part needs to move; go backwards since source and destination ranges overlap
    @inbounds for i in pv.nbuffer:-1:1
        pv.buffer[i + n_diff] = pv.buffer[i]
    end

    # write new indices to buffer in reverse order (first particles in the array to be used up first)
    # @inbounds pv.buffer[1:n_diff] = n:-1:old_len+1
    @inbounds @simd for i in 1:n_diff
        pv.buffer[i] = n + 1 - i
    end
    @inbounds pv.nbuffer += n_diff
end

"""
    update_particle_buffer_new_particle!(pv::ParticleVector{D}, position) where D

Update the buffer in a `ParticleVector` instance when a new particle is created. This writes the index of the new particle
(the last index stored in the active part of the buffer) to the `index` vector at position `position`, and reduces
the length of the active part of the buffer by 1.

# Positional arguments
* `pv`: `ParticleVector` instance
* `position`: the position in the `index` vector to which to write the index of the new particle
"""
@inline function update_particle_buffer_new_particle!(pv::ParticleVector{D}, position) where D
    # position is where we will be writing to
    @inbounds pv.index[position] = pv.buffer[pv.nbuffer]
    pv.nbuffer -= 1
end

"""
    update_particle_buffer_new_particle!(pv::ParticleVector{D}, pia, species) where D

Update the buffer in a `ParticleVector` instance when a new particle is created at the end of the particle array, and reduces
the length of the active part of the buffer by 1.
This assumes that the `pia` structure has already an updated particle count (that accounts for the newly created particle),
as the index of the new particle taken from the buffer is written to `pv.index.[pia.index_last[species]]`.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `species`: the index of the species of which a new particle is created
"""
@inline function update_particle_buffer_new_particle!(pv::ParticleVector{D}, pia, species) where D
    update_particle_buffer_new_particle!(pv, pia.index_last[species])
end

"""
    map_cont_index(particle_indexer, i)

Maps a continuous index in the range `[0, n_local-1]` to an index in the particle array given
a `ParticleIndexer` instance describing how particle indices are split across 2 groups.

# Positional arguments
* `particle_indexer`: the `ParticleIndexer` instance
* `i`: the index to map
"""
@inline function map_cont_index(particle_indexer, i)
    return ifelse(i < particle_indexer.n_group1, 
                  i + particle_indexer.start1, 
                  i + (particle_indexer.start2 - particle_indexer.n_group1))
end

"""
    map_cont_index(pia, cell, species, i)

Maps a continuous index in the range `[0, n_local-1]` to an index in the particle array
for particles of a specific species in a specific cell.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particles are located
* `species`: the index of the particles' species
* `i`: the index to map
"""
@inline function map_cont_index(pia, cell, species, i)
    @inbounds return map_cont_index(pia.indexer[cell, species], i)
end

"""
    function particle_ranges(indexer)

Returns a tuple of the two ranges of a `ParticleIndexer` struct.

# Positional arguments
* `indexer`: a `ParticleIndexer` struct
   
# Example Usage
```
for particle_range in particle_ranges(indexer), part_id in particle_range
    ... # loops through every particle
end
```
"""
function particle_ranges(indexer::ParticleIndexer)
    r1 = indexer.n_group1 > 0 ? (indexer.start1:indexer.end1) : (Int64(1):Int64(0))
    r2 = indexer.n_group2 > 0 ? (indexer.start2:indexer.end2) : (Int64(1):Int64(0))
    return (r1, r2)
end

"""
    update_particle_indexer_new_particle!(pia, cell, species)

Update a `ParticleIndexerArray` instance when a particle of a given species in a given cell is created.
This places the particle index in the 2-nd group of particle indices in the `ParticleIndexer` instance.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is created
* `species`: the index of the species of which the particle is created
"""
@inline function update_particle_indexer_new_particle!(pia, cell, species)
    @inbounds indexer = pia.indexer[cell, species]

    @inbounds pia.index_last[species] += 1
    @inbounds pia.n_total[species] += 1

    indexer.n_local += 1
    indexer.n_group2 += 1

    @inbounds indexer.start2 = indexer.start2 > 0 ? indexer.start2 : pia.index_last[species]
    @inbounds indexer.end2 = pia.index_last[species]
end

"""
    delete_particle!(pv::ParticleVector{D}, pia, cell, species, i) where D

Delete particle with index i of species `species` in cell `cell`
and update the particle indexers and buffers accordingly. This changes the ordering of the non-deleted particles in the cell.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
* `i`: the index of the particle to delete
"""
@inline function delete_particle!(pv::ParticleVector{D}, pia, cell, species, i) where D
    # check in which group we are in
    @inbounds indexer = pia.indexer[cell, species]

    if (indexer.n_group2 > 0) && (i >= indexer.start2) && (i <= indexer.end2)
        @inbounds last_index_group2 = pv.index[indexer.end2]
        @inbounds pv.index[indexer.end2] = pv.index[i]
        @inbounds pv.index[i] = last_index_group2
        delete_particle_end_group2!(pv, pia, cell, species)
    else
        @inbounds last_index_group1 = pv.index[indexer.end1]
        @inbounds pv.index[indexer.end1] = pv.index[i]
        @inbounds pv.index[i] = last_index_group1
        delete_particle_end_group1!(pv, pia, cell, species)
    end
end

"""
    delete_particle_and_cell!(pv::ParticleVector{D}, pia, cell, species, i) where D

Delete particle with index i of species `species` in cell `cell`, as [`delete_particle!`](@ref) does,
additionally swapping the `pv.cell` entries along with the `pv.index` entries, so that `pv.cell` stays
paired with the particle occupying each index.

Intended for functions that iterate over a cell's particles in reverse order and maintain `pv.cell`
themselves, such as convection with an outflow boundary.
Functions for which `pv.cell` (for example, merging functions) holds no meaningful data should use [`delete_particle!`](@ref) instead
and avoid the extra swap.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
* `i`: the index of the particle to delete
"""
@inline function delete_particle_and_cell!(pv::ParticleVector{D}, pia, cell, species, i) where D
    # check in which group we are in
    @inbounds indexer = pia.indexer[cell, species]

    if (indexer.n_group2 > 0) && (i >= indexer.start2) && (i <= indexer.end2)
        @inbounds last_index_group2 = pv.index[indexer.end2]
        @inbounds last_cell_group2 = pv.cell[indexer.end2]
        @inbounds pv.index[indexer.end2] = pv.index[i]
        @inbounds pv.cell[indexer.end2] = pv.cell[i]
        @inbounds pv.index[i] = last_index_group2
        @inbounds pv.cell[i] = last_cell_group2
        delete_particle_end_group2!(pv, pia, cell, species)
    else
        @inbounds last_index_group1 = pv.index[indexer.end1]
        @inbounds last_cell_group1 = pv.cell[indexer.end1]
        @inbounds pv.index[indexer.end1] = pv.index[i]
        @inbounds pv.cell[indexer.end1] = pv.cell[i]
        @inbounds pv.index[i] = last_index_group1
        @inbounds pv.cell[i] = last_cell_group1
        delete_particle_end_group1!(pv, pia, cell, species)
    end
    return nothing
end

"""
    delete_particle_end!(pv::ParticleVector{D}, pia, cell, species) where D

Delete the last particle of species `species` in cell `cell`: if particles are present in the 2nd
group of the indices stored in the `ParticleIndexer` instance, it will delete the last particle in that group;
otherwise it will delete the last particle in the 1st group of particles pointed to by the `ParticleIndexer` instance.
If no particles are present in the cell, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
"""
@inline function delete_particle_end!(pv::ParticleVector{D}, pia, cell, species) where D
    @inbounds if pia.indexer[cell, species].n_group2 > 0
        delete_particle_end_group2!(pv, pia, cell, species)
    else
        delete_particle_end_group1!(pv, pia, cell, species)
    end
end

"""
    delete_particle_end_group1!(pv::ParticleVector{D}, pia, cell, species) where D

Delete particle with index `pia.indexer[cell, species].end1`` of species `species` in cell `cell`
and update the particle indexers and buffers accordingly (i.e. delete the last particle in the 1st group of particles
of a given species in a given cell). This also sets the weight of the deleted particle to 0.
If no particles are present in the 1st group of particles, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
"""
@inline function delete_particle_end_group1!(pv::ParticleVector{D}, pia, cell, species) where D
    @inbounds indexer = pia.indexer[cell, species]
    index_last = pia.index_last

    if indexer.n_group1 == 0
        return nothing
    end

    index_of_deleted = indexer.end1

    # set weight to 0
    @inbounds pv[index_of_deleted].w = 0.0

    indexer.n_local -= 1
    indexer.end1 -= 1
    indexer.n_group1 -= 1

    new_last = false
    @inbounds if index_of_deleted == index_last[species]
        new_last = true
        @inbounds index_last[species] -= 1
    end

    @inbounds pia.n_total[species] -= 1

    # deleted last particle from group1
    if indexer.end1 < indexer.start1
        indexer.start1 = 0
        indexer.end1 = -1

        if new_last
            find_index_last_after_group1_delete!(pia, cell, species)
        end
    end

    # add the deleted particle to the buffer
    pv.nbuffer += 1
    @inbounds pv.buffer[pv.nbuffer] = pv.index[index_of_deleted]
    return nothing
end

"""
    delete_particle_end_group2!(pv::ParticleVector{D}, pia, cell, species) where D

Delete particle with index `pia.indexer[cell, species].end2`` of species `species` in cell `cell`
and update the particle indexers and buffers accordingly (i.e. delete the last particle in the 2nd group of the particles
of a given species in a given cell). This also sets the weight of the deleted particle to 0.
If no particles are present in the 2nd group of particles, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
"""
@inline function delete_particle_end_group2!(pv::ParticleVector{D}, pia, cell, species) where D
    @inbounds indexer = pia.indexer[cell, species]
    index_last = pia.index_last

    if indexer.n_group2 == 0
        return nothing
    end

    index_of_deleted = indexer.end2

    # set weight to 0
    @inbounds pv[index_of_deleted].w = 0.0

    indexer.n_local -= 1
    indexer.end2 -= 1
    indexer.n_group2 -= 1

    new_last = false
    @inbounds if index_of_deleted == index_last[species]
        new_last = true
        index_last[species] -= 1
    end

    @inbounds pia.n_total[species] -= 1

    # deleted last particle from group2
    if indexer.end2 < indexer.start2
        indexer.start2 = 0
        indexer.end2 = -1

        # need to find new index_last
        if new_last
            find_index_last_after_group2_delete!(pia, cell, species)
        end
    end

    # add the deleted particle to the buffer
    @inbounds pv.nbuffer += 1
    @inbounds pv.buffer[pv.nbuffer] = pv.index[index_of_deleted]
    return nothing
end



"""
    delete_batch_end!(pv::ParticleVector{D}, pia, cell, species, n) where D

Delete the last `n` particles of species `species` in cell `cell`: first any particles in the 2nd
group of the indices stored in the `ParticleIndexer` instance will be deleted;
followed by particles in the 1st group of particles pointed to by the `ParticleIndexer` instance (starting at the end
of each group)
If no particles are present in the cell, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.
This updates the indexing, the buffer, `n_total` and `index_last`.
It is equivalent to calling [`delete_particle_end!`](@ref) `n` times, but does the bookkeeping
once for the whole batch and resolves `index_last` with at most one scan over the cells.
**Note**: this assumes that `n <= n_group1 + n_group2`.

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is deleted
* `species`: the index of the species of which the particle is deleted
"""
@inline function delete_batch_end!(pv::ParticleVector{D}, pia, cell, species, n) where D
    if n == 0
        return nothing
    end

    @inbounds indexer = pia.indexer[cell, species]
    index_last = pia.index_last

    n_g2 = min(n, indexer.n_group2)
    # clamped so that an over-large `n` deletes what is there and stops, as repeated
    # calls to delete_particle_end! would, rather than running off the start of group1
    n_g1 = min(n - n_g2, indexer.n_group1)

    if n_g2 > 0
        # the deleted indices run end2, end2-1, ..., so `index_last` is affected only if
        # `end2` holds it, in which case every one of the `n_g2` deletions decrements it
        @inbounds was_last = indexer.end2 == index_last[species]

        delete_batch_end_group2!(pv, indexer, n_g2)
        @inbounds pia.n_total[species] -= n_g2

        if was_last
            if indexer.n_group2 == 0
                # emptied group2, the new index_last is elsewhere. Note that group1 of this
                # cell has not been touched yet, so it is still a valid candidate.
                find_index_last_after_group2_delete!(pia, cell, species)
            else
                @inbounds index_last[species] -= n_g2
            end
        end
    end

    if n_g1 > 0
        # same reasoning as for group2; `index_last` may have been reset above, so this
        # has to be re-tested rather than carried over
        @inbounds was_last = indexer.end1 == index_last[species]

        delete_batch_end_group1!(pv, indexer, n_g1)
        @inbounds pia.n_total[species] -= n_g1

        if was_last
            if indexer.n_group1 == 0
                find_index_last_after_group1_delete!(pia, cell, species)
            else
                @inbounds index_last[species] -= n_g1
            end
        end
    end
    return nothing
end

"""
    find_index_last_after_group2_delete!(pia, cell, species)

Find and set the new value of `pia.index_last[species]` after the 2nd group of particles of
species `species` in cell `cell` has been emptied whilst holding the last index.
Cells before `cell` are searched for a non-empty 2nd group; failing that, *all* cells are
searched for a non-empty 1st group; failing that, `index_last` is set to 0.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell the particles were deleted from
* `species`: the index of the species the particles were deleted from
"""
function find_index_last_after_group2_delete!(pia, cell, species)
    index_last = pia.index_last

    @inbounds for c in cell-1:-1:1
        indexer_c = pia.indexer[c, species]
        if indexer_c.n_group2 > 0
            index_last[species] = indexer_c.end2
            return nothing
        end
    end

    # if we start searching for group1, we need to include all cells!
    @inbounds for c in pia.n_cells:-1:1
        indexer_c = pia.indexer[c, species]
        if indexer_c.n_group1 > 0
            index_last[species] = indexer_c.end1
            return nothing
        end
    end

    @inbounds index_last[species] = 0
    return nothing
end

"""
    find_index_last_after_group1_delete!(pia, cell, species)

Find and set the new value of `pia.index_last[species]` after the 1st group of particles of
species `species` in cell `cell` has been emptied whilst holding the last index.
Only the 1st groups of the cells before `cell` are searched, since a 1st group holding the
last index implies that no 2nd group is populated; failing that, `index_last` is set to 0.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell the particles were deleted from
* `species`: the index of the species the particles were deleted from
"""
function find_index_last_after_group1_delete!(pia, cell, species)
    index_last = pia.index_last

    @inbounds for c in cell-1:-1:1
        indexer_c = pia.indexer[c, species]
        if indexer_c.n_group1 > 0
            index_last[species] = indexer_c.end1
            return nothing
        end
    end

    @inbounds index_last[species] = 0
    return nothing
end

"""
    delete_batch_end_group1!(pv::ParticleVector{D}, indexer, n) where D

Delete `n` particles from the end of the 1st group  of particles of a given species in a given cell
indexed by `indexer`
and update the particle indexer and buffer accordingly. This also sets the weight of the deleted particles to 0.
If `n` is 0, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.
**Note**: 1) This does not check that `n` is not larger than the number of particles in the 1st group of particles.
2) This also does not update `index_last` or `n_total`; use [`delete_batch_end!`](@ref) to have those updated.

# Positional arguments
* `pv`: `ParticleVector` instance
* `indexer`: the `ParticleIndexer` instance
* `n`: the number of particles to delete
"""
@inline function delete_batch_end_group1!(pv::ParticleVector{D}, indexer, n) where D
    if n == 0
        return nothing
    end

    # hoisted out of the loop: `pv` and `indexer` are mutable, so these would otherwise be
    # re-loaded on every iteration. The true index is read once and reused for both the
    # buffer entry and the weight, instead of going through `pv[i]` (which re-reads `pv.index`)
    index = pv.index
    particles = pv.particles
    buffer = pv.buffer
    nbuffer = pv.nbuffer
    end1 = indexer.end1

    @inbounds for i in 1:n
        true_index = index[end1 - i + 1]
        buffer[nbuffer + i] = true_index
        particles[true_index].w = 0.0
    end
    pv.nbuffer = nbuffer + n

    if n == indexer.n_group1
        indexer.start1 = 0
        indexer.end1 = -1
    else
        indexer.end1 = end1 - n
    end

    indexer.n_local -= n
    indexer.n_group1 -= n
    return nothing
end

"""
    delete_batch_end_group2!(pv::ParticleVector{D}, indexer, n) where D

Delete `n` particles from the end of the 2nd group of particles of a given species in a given cell
indexed by `indexer`
and update the particle indexer and buffer accordingly. This also sets the weight of the deleted particles to 0.
If `n` is 0, the function does nothing. This does not set the value of the `contiguous` field of
`pia` to `false` even if `pia` becomes discontinuous; this has to be done outside of this function.
**Note**: 1) This does not check that `n` is not larger than the number of particles in the 2nd group of particles of species
in the cell. 2) This also does not update `index_last` or `n_total`; use [`delete_batch_end!`](@ref) to have those updated.

# Positional arguments
* `pv`: `ParticleVector` instance
* `indexer`: the `ParticleIndexer` instance
* `n`: the number of particles to delete
"""
@inline function delete_batch_end_group2!(pv::ParticleVector{D}, indexer, n) where D
    if n == 0
        return nothing
    end

    # see delete_batch_end_group1! for why these are hoisted
    index = pv.index
    particles = pv.particles
    buffer = pv.buffer
    nbuffer = pv.nbuffer
    end2 = indexer.end2

    @inbounds for i in 1:n
        true_index = index[end2 - i + 1]
        buffer[nbuffer + i] = true_index
        particles[true_index].w = 0.0
    end
    pv.nbuffer = nbuffer + n

    if n == indexer.n_group2
        indexer.start2 = 0
        indexer.end2 = -1
    else
        indexer.end2 = end2 - n
    end

    indexer.n_local -= n
    indexer.n_group2 -= n
    return nothing
end

"""
    load_species_data(species_filename, species_names)

Load a vector of species data (mass, charge, etc.) from a TOML file.

# Positional arguments
* `species_filename`: the path to the TOML file containing the data
* `species_names`: a list of the names of the species for which to load the data

# Returns
Vector of `Species` filled with data loaded from the file. 
"""
function load_species_data(species_filename, species_names)
    species_data = TOML.parsefile(species_filename)

    res = Vector{Species}()

    for species_name in species_names
        push!(res, Species(species_name, species_data[species_name]["mass"], species_data[species_name]["charge"],
                           q_e * species_data[species_name]["charge"] / species_data[species_name]["mass"]))
    end

    return res
end


"""
    load_species_data(species_filename, species_name::String)

Load a vector of species data (mass, charge, etc.) from a TOML file for a single species.

# Positional arguments
* `species_filename`: the path to the TOML file containing the data
* `species_name`: the name of the species for which to load the data

# Returns
Vector of `Species` filled with data loaded from the file.
"""
function load_species_data(species_filename, species_name::String)
    return load_species_data(species_filename, [species_name])
end

"""
    squash_pia!(pv::ParticleVector{D}, pia, species) where D

Restore the continuity of indices in a `ParticleVector` and associated
`ParticleIndexerArray` instance for a specific species.
If for this species the instance has `contiguous == true`, nothing will be done.

# Positional arguments
* `pv`: the `ParticleVector`
* `pia`: the `ParticleIndexerArray` instance
* `species`: the index of the species for which to restore continuity of indices
"""
function squash_pia!(pv::ParticleVector{D}, pia, species) where D
    if pia.contiguous[species]
        return
    else
        n_cells = pia.n_cells
        if n_cells > 1
            @inbounds last_end = pia.indexer[1, species].end1 > 0 ? pia.indexer[1, species].end1 : 0
            for i in 1:n_cells-1
                @inbounds indexer = pia.indexer[i+1, species]

                offset = indexer.start1 - (last_end + 1)
                if offset > 0
                    indexer.start1 -= offset
                    indexer.end1 -= offset

                    s1 = indexer.start1
                    e1 = indexer.end1
                    @inbounds for j in s1:e1
                        pv.index[j] = pv.index[j+offset]
                        pv.cell[j] = pv.cell[j+offset]
                    end
                end
                last_end = indexer.end1 > 0 ? indexer.end1 : last_end
            end

            for i in 1:n_cells
                @inbounds indexer = pia.indexer[i, species]

                if indexer.n_group2 > 0
                    offset = indexer.start2 - (last_end + 1)
                    if offset > 0
                        indexer.start2 -= offset
                        indexer.end2 -= offset
                        
                        s2 = indexer.start2
                        e2 = indexer.end2
                        @inbounds for j in s2:e2
                            pv.index[j] = pv.index[j+offset]
                            pv.cell[j] = pv.cell[j+offset]
                        end
                    end
                    last_end = indexer.end2 > 0 ? indexer.end2 : last_end
                end
            end
        else
            @inbounds if pia.indexer[1, species].n_group2 > 0
                @inbounds e1 = pia.indexer[1, species].end1 > 0 ? pia.indexer[1, species].end1 : 0
                @inbounds offset = pia.indexer[1, species].start2 - (e1 + 1)

                if offset > 0
                    @inbounds pia.indexer[1, species].start2 -= offset
                    @inbounds pia.indexer[1, species].end2 -= offset

                    @inbounds s2 = pia.indexer[1, species].start2
                    @inbounds e2 = pia.indexer[1, species].end2
                    @inbounds for j in s2:e2
                        pv.index[j] = pv.index[j+offset]
                        pv.cell[j] = pv.cell[j+offset]
                    end
                end
            end
        end
        @inbounds pia.contiguous[species] = true
        @inbounds pia.index_last[species] = pia.n_total[species]
    end
end

"""
    squash_pia!(particles, pia)

Restore the continuity of indices in a list of `ParticleVector`s and the associated
`ParticleIndexerArray` instance for all species.
If for a specific species the instance has `contiguous == true`, nothing will be done.

# Positional arguments
* `particles`: the list of `ParticleVector`s for all species in the flow
* `pia`: the `ParticleIndexerArray` instance
"""
function squash_pia!(particles, pia)
    for species in 1:length(pia.contiguous)
        @inbounds if !pia.contiguous[species]
            @inbounds squash_pia!(particles[species], pia, species)
        end
    end
end

"""
    update_buffer_index_new_particle!(pv::ParticleVector{D}, pia, cell, species) where D

Update a `ParticleIndexerArray` and the buffer in a `ParticleVector` instance
when a particle of a given species in a given cell is created. The particle index is added
to the second group of particles pointed to by the `ParticleIndexer`.
See the documentation of [`update_particle_indexer_new_particle!`](@ref update_particle_indexer_new_particle!)
and [`update_particle_buffer_new_particle!`](@ref update_particle_buffer_new_particle!)

# Positional arguments
* `pv`: `ParticleVector` instance
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the cell in which the particle is created
* `species`: the index of the species of which the particle is created
"""
@inline function update_buffer_index_new_particle!(pv::ParticleVector{D}, pia, cell, species) where D
    update_particle_indexer_new_particle!(pia, cell, species)
    update_particle_buffer_new_particle!(pv, pia, species)
end

"""
    get_group2_append_cell(pia, cell, species)

Find a cell to the 2nd group of which new particles of a given species can be appended
(at `pia.index_last[species] + 1`) without breaking the ordering of the 2nd groups by cell index
assumed by [`squash_pia!`](@ref). This is `cell` itself, unless a cell with a higher index has a
non-empty 2nd group, in which case the highest such cell is returned.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `cell`: the index of the preferred cell
* `species`: the index of the species

# Returns
The index of the cell.
"""
function get_group2_append_cell(pia, cell, species)
    @inbounds for c in pia.n_cells:-1:cell+1
        if pia.indexer[c, species].n_group2 > 0
            return c
        end
    end
    return cell
end

"""
    add_particle!(pv::ParticleVector{D1}, position, w, v::SVector{3,Float64}, x::SVector{D2,Float64}) where {D1,D2}

Create a new particle in a `ParticleVector` instance at position `position`.
The `ParticleIndexer`/`ParticleIndexerArray` instances should be updated
independently. See [`update_particle_buffer_new_particle!`](@ref) for more information
regarding how the buffer of the `ParticleVector` is updated. This should not be used
to update an existing particle. Particles at positions before `position` should exist
in the `ParticleVector` array. Any components of `x` that exceed the `x` dimension of `pv`
are discarded.

# Positional arguments
* `pv`: `ParticleVector` instance
* `position`: the position in the `index` vector to which to write the index of the new particle
* `w`: the computational weight of the particle to create
* `v`: the velocity of the particle to create
"""
@inline function add_particle!(pv::ParticleVector{D1}, position, w, v::SVector{3,Float64}, x::SVector{D2,Float64}) where {D1,D2}
    update_particle_buffer_new_particle!(pv, position)

    x_trunc = x[SOneTo(D1)]
    @inbounds pv[position] = Particle{D1}(w, v, x_trunc)
end

"""
    set_x(x::SVector{D,Float64}, val::Float64) where D

Set the `x` component of a Particle position vector.

# Positional arguments
* `x`: position vector
* `val`: value to write in the 1-st component of the position vector

# Returns
New position vector.
"""
@inline function set_x(x::SVector{D,Float64}, val::Float64) where D
    return Base.setindex(x, val, 1)
end


"""
    pretty_print_pia(pia, species)

Display a `ParticleIndexerArray` instance by showing the starting/ending indices of the groups over all cells
for a specific species.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance
* `species`: the index of the species for which the indices are displayed
"""
function pretty_print_pia(pia, species)
    n_cells = pia.n_cells
    println("Total: $(pia.n_total[species]), index_last: $(pia.index_last[species])")
    for cell in 1:n_cells
        out_string = ""
        if pia.indexer[cell,species].n_group1 > 0
            out_string *= "Cell $cell: group1: [$(pia.indexer[cell,species].start1), $(pia.indexer[cell,species].end1)]"
        end
        if pia.indexer[cell,species].n_group2 > 0
            if pia.indexer[cell,species].n_group1 > 0
                out_string *= " group2: [$(pia.indexer[cell,species].start2), $(pia.indexer[cell,species].end2)]"
            else
                out_string *= "Cell $cell: group2: [$(pia.indexer[cell,species].start2), $(pia.indexer[cell,species].end2)]"
            end
        end
        if out_string != ""
            println(out_string)
        end
    end
end

"""
    count_disordered_particles(pv::ParticleVector{D}, pia, species) where D

Count number of particles of species for which `pv.index[i] != i + offset(cell)`. The larger this
count, the less orderly the layout of particles in memory, which can potentially lead
to decreased performance. This only considers particles present in the simulation,
i.e. `i<=pia.n_total[species]`, assumes contiguous indexing, and that particles
are only pointed to by the first group of a `ParticleIndexer`, which is the case after
particles have been sorted.

In case `use_offset` is `false`, the value of `offset` is always 0, so the function simply
counts all particles where `pv.index[i] != i`. If `use_offset` is set to `true`,
for each cell `cell`, the offset is whilst iterating over the particles in a cell. So in case the indexing in a cell
is simply offset by a constant value, or a subset of indices are offset by a constant value,
and particles are still laid out continuously in memory,
this provides a more accurate measurement of the degree of fragmentation of the particle array.

# Positional arguments
* `pv`: the `ParticleVector` instance for which to compute the metric
* `pia`: the `ParticleIndexerArray` instance
* `species`: the index of the species for which the metric is computed

# Keyword arguments
* `use_offset`: whether to account for cell-specific offsets in the indexing

# Returns
The number of particles where the index to the `index` array and
the value of the `index` array do not coincide.
"""
function count_disordered_particles(pv::ParticleVector{D}, pia, species; use_offset=true) where D
    count = 0

    if use_offset
        n_cells = pia.n_cells
        for cell in 1:n_cells
            offset = 0
            if pia.indexer[cell,species].n_group1 > 0
                s1 = pia.indexer[cell,species].start1
                e1 = pia.indexer[cell,species].end1
                offset = pv.index[s1] - s1
                # we skip the 1st particle because for it the condition holds
                # by definition of the offset
                for i in s1+1:e1
                    if pv.index[i] != i + offset
                        count += 1
                        # we try to find a subset that still is laid out correctly
                        # so for that we set offset to a new value
                        offset = pv.index[i] - i
                    end
                end
            end
        end
    else
        for i in 1:pia.n_total[species]
            if pv.index[i] != i
                count += 1
            end
        end
    end

    return count
end

"""
    check_pia_is_correct(pia, species)

Check that a `ParticleIndexerArray` instance entries are correct. This means that
for each cell for each species, the following should hold:
    * `n_local == n_group1 + n_group2`
    * if `n_group1 > 0`, then `n_group1 == end1 - start1 + 1`
    * if `n_group1 == 0`, then `start1 == 0`, `end1 == -1`
    * if `n_group2 > 0`, then `n_group2 == end2 - start2 + 1`
    * if `n_group2 == 0`, then `start2 == 0`, `end2 == -1`
    * `pia.n_total[species] == sum([pia.indexer[cell, species].n_local for cell in 1:n_cells])`
and `index_last[species]` points to the last index used.

# Positional arguments
* `pia`: the `ParticleIndexerArray` instance for which to check consistency
* `species`: the species for which to check indexing

# Returns
If indexing is incorrect in a cell `i`, returns `(false, i)`.

If the total number of particles as given by cell-wise particle indices
is not equal to `pia.n_total[species]`, returns `(false, 0)`.

If `index_last[species] < pia.n_total[species]`, returns `(false, -1)`.

If `index_last[species]` is not the largest value of the indices
pointed to by the groups, returns `(false, -2)`.

If indexing is correct, returns `(true, 0)`.
"""
function check_pia_is_correct(pia, species)
    # the code here explicitly does not use @inbounds
    # as we aim for correctness, not efficiency
    n_cells = pia.n_cells

    n_tot = 0

    n_last = 0

    for i in 1:n_cells
        if pia.indexer[i,species].n_local != pia.indexer[i,species].n_group1 + pia.indexer[i,species].n_group2
            return false, i
        end

        n_tot += pia.indexer[i,species].n_local

        s1 = pia.indexer[i,species].start1
        e1 = pia.indexer[i,species].end1
        if pia.indexer[i,species].n_group1 > 0
            if pia.indexer[i,species].n_group1 != e1 - s1 + 1
                return false, i
            end
            n_last = max(n_last, e1)
        else
            if s1 != 0 || e1 != -1
                return false, i
            end
        end

        
        s2 = pia.indexer[i,species].start2
        e2 = pia.indexer[i,species].end2
        if pia.indexer[i,species].n_group2 > 0
            if pia.indexer[i,species].n_group2 != e2 - s2 + 1
                return false, i
            end
            n_last = max(n_last, e2)
        else
            if s2 != 0 || e2 != -1
                return false, i
            end
        end
    end

    if n_tot != pia.n_total[species]
        return false, 0
    end

    if pia.index_last[species] < pia.n_total[species]
        return false, -1
    end

    if n_last != 0
        if n_last != pia.index_last[species]
            return false, -2
        end
    end

    return true, 0
end

"""
    check_unique_index(pv::ParticleVector{D}, pia, species) where D

Test that for all particles in a simulation, no two indices
are the same, i.e. no two particles `i` and `j`, `i!=j` point
to the same underlying particle.
This function allocates a temporary array and is thus intended for
debugging/verifying code and not for efficient simulations.
It also checks that any particles present in the buffer are not
pointed to by the indexing.

# Positional arguments
* `pv`: the `ParticleVector` instance for which to check indexing
* `pia`: the `ParticleIndexerArray` instance
* `species`: the species for which to check indexing

# Returns
If a particle exists to which more than 1 index is pointing,
and particles in the buffer ARE NOT pointed to by the indicies,
returns `(false, n_index)`, where `n_index` is the number
of indices pointing to the same particle.

If a particle exists to which more than 1 index is pointing,
and particles in the buffer ARE pointed to by the indicies,
returns `(false, -n_index)`, where `n_index` is the number
of indices pointing to the same particle.

If no particles exist to which more than 1 index is pointing,
but a particle in a buffer is pointed to by the indexing,
returns `(false, -1)`.

If indexing is correct, returns `(true, 0)`.
"""
function check_unique_index(pv::ParticleVector{D}, pia, species) where D
    # the code here explicitly does not use @inbounds
    # as we aim for correctness, not efficiency
    n_cells = pia.n_cells

    n_counts = zeros(Int64, length(pv.index))

    retcode = 1
    for cell in 1:n_cells
        s1 = pia.indexer[cell, species].start1
        e1 = pia.indexer[cell, species].end1

        for i in s1:e1
            true_index = pv.index[i]
            n_counts[true_index] += 1
        end

        s2 = pia.indexer[cell, species].start2
        e2 = pia.indexer[cell, species].end2

        for i in s2:e2
            true_index = pv.index[i]
            n_counts[true_index] += 1
        end
    end

    n_index = maximum(n_counts)

    for pid in pv.buffer[1:pv.nbuffer]
        if n_counts[pid] > 0
            retcode = -1
            break
        end
    end
    
    if n_index > 1
        return false, n_index*retcode
    end

    if retcode == -1
        return false, -1
    end

    return true, 0
end

"""
    check_unique_buffer(pv::ParticleVector{D}) where D

Test that the buffer elements in the active part of a buffer in a `ParticleVector` instance
are unique (active part is `pv.buffer[1:pv.nbuffer]`).
This function allocates a temporary dictionary and is thus intended for
debugging/verifying code and not for efficient simulations.

# Positional arguments
* `pv`: the `ParticleVector` instance for which to check buffer

# Returns
If a non-unique index is in the active part of the buffer, the
function returns `(false, i)`, where `i` is the first location at which
the non-unique index is encountered **for the second time**
(so if it is present at locations `i1, i2, i3, etc.`, `i2` will be returned).

If buffer is correct, returns `(true, 0)`.
"""
function check_unique_buffer(pv::ParticleVector{D}) where D
    # the code here explicitly does not use @inbounds
    # as we aim for correctness, not efficiency
    index_counts = Dict{Int64,Int64}()

    for i in 1:pv.nbuffer
        pid = pv.buffer[i]

        if haskey(index_counts, pid)
            return false, i
        else
            index_counts[pid] = 1
        end
    end
    
    return true, 0
end

"""
    swap_particles_true_index!(pv1::ParticleVector{D}, pv2::ParticleVector{D}, i, j) where D

Swap particles `pv1.particles[i]` and `pv2.particles[j]` in two `ParticleVector` instances. This does not update any
associated indices or buffers. This uses the underlying ("true") indices of the particles.

# Positional arguments
* `pv1`: the first `ParticleVector`
* `pv2`: the second `ParticleVector`
* `i`: the underlying index of the particle in `pv1`
* `j`: the underlying index of the particle in `pv2`
"""
@inline function swap_particles_true_index!(pv1::ParticleVector{D}, pv2::ParticleVector{D}, i, j) where D
    # TODO: check if inlining speeds things up or slows them down, doesn't seem to have an impact
    @inbounds p1 = pv1.particles[i]
    @inbounds p2 = pv2.particles[j]

    tmp_w = p1.w
    tmp_v = p1.v
    tmp_x = p1.x

    p1.w = p2.w
    p1.v = p2.v
    p1.x = p2.x

    p2.w = tmp_w
    p2.v = tmp_v
    p2.x = tmp_x
end

"""
    swap_particles!(pv1::ParticleVector{D}, pv2::ParticleVector{D}, i, j) where D

Swap particles `pv1[i]` and `pv2[j]` in two `ParticleVector` instances. This does not update any
associated indices or buffers.

# Positional arguments
* `pv1`: the first `ParticleVector`
* `pv2`: the second `ParticleVector`
* `i`: index of the particle in `pv1`
* `j`: index of the particle in `pv2`
"""
function swap_particles!(pv1::ParticleVector{D}, pv2::ParticleVector{D}, i, j) where D
    # TODO: check if inlining speeds things up or slows them down, doesn't seem to have an impact
    @inbounds p_i = pv1.index[i]
    @inbounds p_j = pv2.index[j]
    swap_particles_true_index!(pv1, pv2, p_i, p_j)
end

"""
    restore_particle_ordering!(pv::ParticleVector{D}, inv_map::Vector{Int64}) where D

Restore the ordering of particles in a ParticleVector so that pv.index[i] == i.
This function ensures that:
1. The index array is restored to identity mapping (pv.index[i] == i)
2. The buffer contains only unused particle indices in descending order
3. Used particles are placed in the first (length(pv.index) - pv.nbuffer) positions

# Positional arguments
* `pv`: ParticleVector instance to restore ordering for
* `inv_map`: Vector of integers to store inverse map (`inv_map[pv.index[i]] == i`)
"""
function restore_particle_ordering!(pv::ParticleVector{D}, inv_map::Vector{Int64}) where D
    n_total = length(pv.index)
    n_used = n_total - pv.nbuffer

    if length(inv_map) < n_total
        resize!(inv_map, n_total)
    end

    fill!(inv_map, 0)

    # 1. Build an inverse map: which logical particle is in which physical slot?
    # inv_map[physical_slot] = logical_id
    @inbounds for i in 1:n_used
        inv_map[pv.index[i]] = i
    end

    @inbounds for i in 1:n_used
        current_phys_pos = pv.index[i]  # actual position of particle
        if current_phys_pos != i
            # Identify which logical particle is currently occupying Physical Slot 'i'
            displaced_logical_id = inv_map[i]
            
            # Swap the particle data
            swap_particles_true_index!(pv, pv, i, current_phys_pos)

            # Update the mappings to reflect the swap
            # Logical 'i' is now at Physical 'i'
            pv.index[i] = i
            inv_map[i] = i
            
            if displaced_logical_id > 0
                # We kicked out a 'real' particle, tell it where it now lives
                pv.index[displaced_logical_id] = current_phys_pos
                inv_map[current_phys_pos] = displaced_logical_id
            else
                # We kicked out garbage. 
                # Just mark the old physical spot as containing garbage.
                inv_map[current_phys_pos] = 0
            end
        end
    end

    # 3. Finalize the index array for unused slots
    @inbounds @simd for i in (n_used + 1):n_total
        pv.index[i] = i
    end

    # 4. Restore the buffer to descending order of unused slots
    @inbounds @simd for i in 1:pv.nbuffer
        pv.buffer[i] = n_total - i + 1
    end
end

"""
    restore_particle_ordering!(pv::ParticleVector{D}, pia, species, inv_map::Vector{Int64}) where D

Restore the ordering of particles in a ParticleVector and update the associated ParticleIndexerArray.
This function calls [`restore_particle_ordering!`](@ref) to restore the particle ordering and then updates
`pia.index_last[species]` to reflect the new contiguous indexing.

# Positional arguments
* `pv`: ParticleVector instance to restore ordering for
* `pia`: ParticleIndexerArray instance to update
* `species`: the index of the species for which to update index_last
* `inv_map`: Vector of integers to store inverse map (`inv_map[pv.index[i]] == i`)
"""
function restore_particle_ordering!(pv::ParticleVector{D}, pia, species, inv_map::Vector{Int64}) where D
    restore_particle_ordering!(pv, inv_map)
    @inbounds pia.index_last[species] = length(pv.index) - pv.nbuffer
end