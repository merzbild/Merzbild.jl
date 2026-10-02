@muladd begin


"""
    fp_linear!(rng, collision_data_fp, interaction, particles::ParticleVector{D}, pia, cell, species, species_data, Δt, V) where D

Model single-species elastic collisions using a linear Fokker-Planck approximation.

# Positional arguments
* `rng`: the random number generator
* `collision_data_fp`: `CollisionDataFP` instance used for storing collisional quantities
* `interaction`: 2-dimensional array of `Interaction` instances for all possible species pairs
* `particles`: `ParticleVector` of the particles being collided
* `pia`: the `ParticleIndexerArray`
* `cell`: the index of the cell in which collisions are performed
* `species`: the index of the species for which collisions are performed
* `species_data`: the vector of `SpeciesData`
* `Δt`: timestep
* `V`: cell volume

# References
* M.H. Gorji, M. Torrilhon, P. Jenny, Fokker-Planck model for computational studies of monatomic rarefied gas flows.
    [J. Fluid Mech., 2011](https://doi.org/10.1017/jfm.2011.188).
"""
function fp_linear!(rng, collision_data_fp, interaction, particles::ParticleVector{D}, pia, cell, species, species_data, Δt, V) where D
    @inbounds indexer = pia.indexer[cell, species]
    n_local = indexer.n_local
    n_begin = indexer.start1
    n_end = indexer.end1

    s2 = indexer.start2
    e2 = indexer.end2

    if n_local < 7
        return nothing
    end

    local_w = 0.0
    es_old = 0.0
    es_new = 0.0
    Krot = 0.0
    Kvib = 0.0
    collision_data_fp.vel_ave = SVector{3,Float64}(0.0, 0.0, 0.0)

    if length(collision_data_fp.xvel_rand) < n_local
        resize!(collision_data_fp.xvel_rand, n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.yvel_rand, n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.zvel_rand, n_local+DELTA_PARTICLES)
    end

    sample_normal_rands!(rng, collision_data_fp, n_local)

    @inbounds for part_id in n_begin:n_end
        collision_data_fp.vel_ave = collision_data_fp.vel_ave + particles[part_id].v * particles[part_id].w
        local_w += particles[part_id].w
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in s2:e2
            collision_data_fp.vel_ave = collision_data_fp.vel_ave + particles[part_id].v * particles[part_id].w
            local_w += particles[part_id].w
        end
    end

    collision_data_fp.vel_ave = collision_data_fp.vel_ave / local_w

    scale_norm_rands!(collision_data_fp, particles, indexer, local_w)

    @inbounds for part_id in n_begin:n_end
        particles[part_id].v = particles[part_id].v - collision_data_fp.vel_ave
        es_old = es_old + (particles[part_id].v[1]^2
                           + particles[part_id].v[2]^2
                           + particles[part_id].v[3]^2) * particles[part_id].w
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in s2:e2
            particles[part_id].v = particles[part_id].v - collision_data_fp.vel_ave
            es_old = es_old + (particles[part_id].v[1]^2
                               + particles[part_id].v[2]^2
                               + particles[part_id].v[3]^2) * particles[part_id].w
        end
    end

    es_old = 0.5 * es_old / local_w

    τ = compute_relaxation_time(interaction, species_data, species, V, es_old, local_w)
    A = exp(-Δt/τ)
    B = (1.0 - A)*τ

    C = sqrt(((2.0 / 3.0) * es_old + (Krot + Kvib) * τ) * (1.0 - exp(-2.0 * Δt/τ)))

    @inbounds for part_id in n_begin:n_end
        i = part_id - n_begin + 1

        particles[part_id].v = particles[part_id].v*A + C*SVector{3,Float64}(collision_data_fp.xvel_rand[i],
                                                                             collision_data_fp.yvel_rand[i],
                                                                             collision_data_fp.zvel_rand[i])
        es_new = es_new + (particles[part_id].v[1]^2
                           + particles[part_id].v[2]^2
                           + particles[part_id].v[3]^2) * particles[part_id].w
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in indexer.start2:indexer.end2
            i = part_id - n_begin + 1

            particles[part_id].v = particles[part_id].v*A + C*SVector{3,Float64}(collision_data_fp.xvel_rand[i],
                                                                                 collision_data_fp.yvel_rand[i],
                                                                                 collision_data_fp.zvel_rand[i])
            es_new = es_new + (particles[part_id].v[1]^2
                               + particles[part_id].v[2]^2
                               + particles[part_id].v[3]^2) * particles[part_id].w
        end
    end

    es_new = 0.5 * es_new / local_w

    alpha = sqrt(es_old / es_new)

    @inbounds for part_id in n_begin:n_end
        particles[part_id].v = alpha*particles[part_id].v + collision_data_fp.vel_ave
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in indexer.start2:indexer.end2
            particles[part_id].v = alpha*particles[part_id].v + collision_data_fp.vel_ave
        end
    end
end

"""
    compute_relaxation_time(interaction, species_data, species, V, es_old, local_w)

Compute the relaxation time for a single-species flow, as given by ``\\tau = 2\\mu / p``.

# Positional arguments
* `interaction`: the `Interaction` instance for the self-interaction of the species in question
* `species_data`: the vector of `SpeciesData`
* `species`: the index of the species for which collisions are performed
* `V`: cell volume
* `es_old`: the total kinetic energy of the particles in the cell, divided by the species' molecular mass
* `local_w`: the total computational weight of the particles in the cell

# Returns
The elastic collision relaxation time.
"""
@inline function compute_relaxation_time(interaction, species_data, species, V, es_old, local_w)
    T = es_old * species_data[species].mass / ((3.0 / 2.0) * k_B)

    nrho = local_w / V
    p = nrho * k_B * T
    μ = interaction.vhs_muref * (T / interaction.vhs_Tref)^interaction.vhs_o

    return 2.0 * μ / p;
end

"""
    sample_normal_rands!(rng, collision_data_fp, n_local)

Sample `3*n_local` normally distributed random numbers (with mean 0 and variance 1), one for each velocity component,
and write them to a `CollisionDataFP` instance.

# Positional arguments
* `rng`: the random number generator
* `collision_data_fp`: `CollisionDataFP` instance used for storing collisional quantities
* `n_local`: the number of particles to sample the numbers for
"""
@inline function sample_normal_rands!(rng, collision_data_fp, n_local)
    @inbounds for i in 1:n_local
        collision_data_fp.xvel_rand[i] = randn(rng)
        collision_data_fp.yvel_rand[i] = randn(rng)
        collision_data_fp.zvel_rand[i] = randn(rng)
    end
end

"""
    scale_norm_rands!(collision_data_fp, particles, indexer, local_w)

Scale sampled normally distributed random numbers velocity component-wise, so that their
weight-averaged means for each component are exactly 0, and their weight-averaged variances
are exactly 1. Weighting by the particles' computational weights is required so that the
Langevin step conserves momentum (and hence energy) exactly for variable-weight particles;
for equal-weight particles this reduces to the plain (unweighted) normalization.

# Positional arguments
* `collision_data_fp`: `CollisionDataFP` instance used for storing collisional quantities
* `particles`: `ParticleVector` of the particles being collided
* `indexer`: the `ParticleIndexer` for the cell/species being collided (`pia.indexer[cell, species]`)
* `local_w`: the total computational weight of the particles in the cell
"""
@inline function scale_norm_rands!(collision_data_fp, particles, indexer, local_w)
    n_begin = indexer.start1
    n_end = indexer.end1
    s2 = indexer.start2
    e2 = indexer.end2

    collision_data_fp.mean = SVector{3,Float64}(0.0, 0.0, 0.0)
    collision_data_fp.stddev = SVector{3,Float64}(0.0, 0.0, 0.0)

    @inbounds for part_id in n_begin:n_end
        i = part_id - n_begin + 1
        w = particles[part_id].w
        collision_data_fp.mean = collision_data_fp.mean + w * SVector{3,Float64}(collision_data_fp.xvel_rand[i],
                                                                                 collision_data_fp.yvel_rand[i],
                                                                                 collision_data_fp.zvel_rand[i])
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in s2:e2
            i = part_id - n_begin + 1
            w = particles[part_id].w
            collision_data_fp.mean = collision_data_fp.mean + w * SVector{3,Float64}(collision_data_fp.xvel_rand[i],
                                                                                     collision_data_fp.yvel_rand[i],
                                                                                     collision_data_fp.zvel_rand[i])
        end
    end

    collision_data_fp.mean = collision_data_fp.mean / local_w

    @inbounds for part_id in n_begin:n_end
        i = part_id - n_begin + 1
        w = particles[part_id].w

        collision_data_fp.xvel_rand[i] -= collision_data_fp.mean[1]
        collision_data_fp.yvel_rand[i] -= collision_data_fp.mean[2]
        collision_data_fp.zvel_rand[i] -= collision_data_fp.mean[3]

        collision_data_fp.stddev = collision_data_fp.stddev + w * SVector{3,Float64}(collision_data_fp.xvel_rand[i]^2,
                                                                                     collision_data_fp.yvel_rand[i]^2,
                                                                                     collision_data_fp.zvel_rand[i]^2)
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in s2:e2
            i = part_id - n_begin + 1
            w = particles[part_id].w

            collision_data_fp.xvel_rand[i] -= collision_data_fp.mean[1]
            collision_data_fp.yvel_rand[i] -= collision_data_fp.mean[2]
            collision_data_fp.zvel_rand[i] -= collision_data_fp.mean[3]

            collision_data_fp.stddev = collision_data_fp.stddev + w * SVector{3,Float64}(collision_data_fp.xvel_rand[i]^2,
                                                                                         collision_data_fp.yvel_rand[i]^2,
                                                                                         collision_data_fp.zvel_rand[i]^2)
        end
    end

    collision_data_fp.stddev = SVector{3,Float64}(sqrt.(local_w ./ collision_data_fp.stddev))

    @inbounds for part_id in n_begin:n_end
        i = part_id - n_begin + 1
        collision_data_fp.xvel_rand[i] *= collision_data_fp.stddev[1]
        collision_data_fp.yvel_rand[i] *= collision_data_fp.stddev[2]
        collision_data_fp.zvel_rand[i] *= collision_data_fp.stddev[3]
    end

    if indexer.n_group2 > 0
        @inbounds for part_id in s2:e2
            i = part_id - n_begin + 1
            collision_data_fp.xvel_rand[i] *= collision_data_fp.stddev[1]
            collision_data_fp.yvel_rand[i] *= collision_data_fp.stddev[2]
            collision_data_fp.zvel_rand[i] *= collision_data_fp.stddev[3]
        end
    end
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
    r1 = indexer.n_group1 > 0 ? (indexer.start1:indexer.end1) : (1:0)
    r2 = indexer.n_group2 > 0 ? (indexer.start2:indexer.end2) : (1:0)
    return (r1, r2)
end

"""
Provides Upper right indecies for a 3x3 matrix
"""
const PAIRS = ((1,1), (1,2), (1,3), (2,2), (2,3), (3,3))

"""
Provides symetric matricies for Matrix construction algorithms
"""
const E_MATS = ntuple(6) do k
    a, b = PAIRS[k]
    M = zeros(3, 3)
    M[a, b] = 1.0
    M[b, a] = 1.0
    SMatrix{3,3,Float64,9}(M)
end

"""
    fp_cubic!(rng, collision_data_fp, interaction, particles::ParticleVector{D}, pia, cell, species, species_data, Δt, V) where D

Model single-species elastic collisions using a cubic Fokker-Planck approximation.

# Positional arguments
* `rng`: the random number generator
* `collision_data_fp`: `CollisionDataFP` instance used for storing collisional quantities
* `interaction`: 2-dimensional array of `Interaction` instances for all possible species pairs
* `particles`: `ParticleVector` of the particles being collided
* `pia`: the `ParticleIndexerArray`
* `cell`: the index of the cell in which collisions are performed
* `species`: the index of the species for which collisions are performed
* `species_data`: the vector of `SpeciesData`
* `Δt`: timestep
* `V`: cell volume

# References
* M.H. Gorji, M. Torrilhon, P. Jenny, Fokker-Planck model for computational studies of monatomic rarefied gas flows.
    [J. Fluid Mech., 2011](https://doi.org/10.1017/jfm.2011.188).
"""
function fp_cubic!(rng, collision_data_fp, interaction, particles::ParticleVector{D}, pia, cell, species, species_data, Δt, V) where D
    @inbounds indexer = pia.indexer[cell, species]

    if indexer.n_local < 7
        return nothing
    end

    local_w::Float64 = 0
    u_ave::SVector{3, Float64} = zeros(SVector{3, Float64})

    # Moments
    u_0_ij::SMatrix{3, 3, Float64} = zeros(SMatrix{3, 3, Float64})
    u_0_ijk::SMatrix{6, 3, Float64} = zeros(SMatrix{6, 3, Float64})
    u_2::Float64 = 0
    u_2_i::SVector{3, Float64} = zeros(SVector{3, Float64})
    u_2_ij::SMatrix{3, 3, Float64} = zeros(SMatrix{3, 3, Float64})
    u_4::Float64 = 0
    u_4_i::SVector{3, Float64} = zeros(SVector{3, Float64})

    lambda::Float64 = 0
    Pr::Float64 = 2.0/3.0

    for particle_range in particle_ranges(indexer), part_id in particle_range
        u_ave += particles[part_id].v * particles[part_id].w
        local_w += particles[part_id].w
    end
    u_ave /= local_w

    for particle_range in particle_ranges(indexer), part_id in particle_range
        w = particles[part_id].w
        # From here on particles[part_id].v is thermal velocity
        c::SVector{3, Float64} = particles[part_id].v = particles[part_id].v - u_ave
        c2 = dot(c, c)
        cc = c * c'
        
        u_2 += c2 * w
        u_4 += c2 * c2 * w
        u_2_i += c2 * c * w
        u_4_i += c2 * c2 * c * w
        u_0_ij += cc * w
        u_2_ij += c2 * cc * w
        s = SVector(cc[1,1], cc[1,2], cc[1,3], cc[2,2], cc[2,3], cc[3,3])
        u_0_ijk += s * c' * w
    end
    u_0_ij /= local_w
    u_0_ijk /= local_w
    u_2 /= local_w
    u_2_i /= local_w
    u_2_ij /= local_w
    u_4 /= local_w
    u_4_i /= local_w
    

    es_old = 0.5 * u_2
    τ = compute_relaxation_time(interaction, species_data, species, V, es_old, local_w)

    alpha = τ * u_2^4
    rho = local_w * species_data[species].mass / V
    p_ij = u_0_ij * rho
    p_deviatoric_ij = 0.5 * (p_ij + p_ij') - (tr(p_ij) / 3.0)*I
    lambda = - 1 / (alpha * rho^3) * abs(det(p_deviatoric_ij))

    x::SVector{9, Float64} = zeros(SVector{9, Float64})
    begin # Construct Matrix
        Am::MMatrix{9,9,Float64} = zeros(MMatrix{9,9,Float64})
        bm::MVector{9,Float64} = zeros(MVector{9,Float64})

        for (r,(i,j)) in enumerate(PAIRS)
            for k in 1:6
                EU::SMatrix{3, 3, Float64} = E_MATS[k] * u_0_ij
                Am[r,k] = EU[i,j] + EU[j,i] # c_il<u_l u_j> + c_jl<u_l u_i>
            end
            for m in 1:3
                Am[r,6+m] = (i==m)*u_2_i[j] + (j==m)*u_2_i[i]
            end
            bm[r] = -2*lambda*u_2_ij[i,j]
        end

        for i in 1:3, (k, (a,b)) in enumerate(PAIRS)
            s = a == b ? 2.0 : 4.0
            Am[6+i,k] = s * u_0_ijk[k, i] + dot(E_MATS[k][i,:], u_2_i)
        end

        Y = (u_4 - u_2^2)*I + 2*(u_2_ij - u_2*u_0_ij)
        R = (3 - 2Pr)/τ * u_2_i + lambda*(-3*u_4_i + u_2*u_2_i + 2*(u_0_ij*u_2_i))

        @inbounds for i in 1:3
            for j in 1:3
                Am[6+i, 6+j] = Y[i,j]
            end
            bm[6+i] = R[i]
        end

        A::SMatrix{9, 9, Float64} = SMatrix{9, 9, Float64}(Am)
        b::SVector{9, Float64} = SVector{9, Float64}(bm)

        x = A\b
    end

    fp_c::SMatrix{3, 3,Float64} = SMatrix{3, 3, Float64}(x[1], x[2], x[3], x[2], x[4], x[5], x[3], x[5], x[6])
    fp_gamma::SVector{3, Float64} = SVector{3, Float64}(x[7], x[8], x[9])

    N_2::Float64 = 0.0
    for particle_range in particle_ranges(indexer), part_id in particle_range
        w = particles[part_id].w
        c::SVector{3, Float64} = particles[part_id].v
        c2 = dot(c, c)

        N_i::SVector{3, Float64} = SVector{3, Float64}(τ*( fp_c[:, 1] * c[1]
                + fp_c[:, 2] * c[2] + fp_c[:, 3] * c[3] + fp_gamma[:] * (c2 - u_2)
                + lambda * (c[:] * c2 - u_2_i[:])))

        N_2 += dot(N_i, N_i) * w
    end
    N_2 /= local_w

    Ã = 2.0 / 3.0 * es_old * (1 - exp(-2 * Δt / τ)) - (Δt / τ)^2 * N_2 / 3.0
    if(Ã < 0)
        throw("Fokker Planck (cubic): Ã is $Ã. Either (Δt / τ) is too big or the simulation is too noisy. ")
    end
    # BC_intermediate = (2.0 / 3.0 * es_old + N_2 * (Δt/τ)^2 / (3 * (exp(-2*Δt/τ) - 1)))
    # B = τ^2 * BC_intermediate *(2*Δt/τ - (1 - exp(-Δt/τ))*(3 - exp(-Δt/τ)))
    # C = τ * BC_intermediate * (1 - exp(-Δt/τ))^2


    if length(collision_data_fp.xvel_rand) < indexer.n_local
        resize!(collision_data_fp.xvel_rand, indexer.n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.yvel_rand, indexer.n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.zvel_rand, indexer.n_local+DELTA_PARTICLES)
    end
    sample_normal_rands!(rng, collision_data_fp, indexer.n_local)
    collision_data_fp.vel_ave = u_ave
    scale_norm_rands!(collision_data_fp, particles, indexer, local_w)

    i::Int64 = 0
    for particle_range in particle_ranges(indexer), part_id in particle_range
        i = i + 1
        c::SVector{3, Float64} = particles[part_id].v
        c2 = dot(c, c)
        
        xi_u::SVector{3, Float64} = SVector{3, Float64}([collision_data_fp.xvel_rand[i], collision_data_fp.yvel_rand[i], collision_data_fp.zvel_rand[i]])
        
        N_i::SVector{3, Float64} = SVector{3, Float64}(τ*( fp_c[:, 1] * c[1]
        + fp_c[:, 2] * c[2] + fp_c[:, 3] * c[3] + fp_gamma[:] * (c2 - u_2)
        + lambda * (c[:] * c2 - u_2_i[:])))
        
        # linear
        # From here on particles[part_id].v is new thermal velocity
        # particles[part_id].v = c * exp(-Δt / τ) + sqrt(2*es_old * (1-exp(-2*Δt/τ))/3.0) * xi_u
        
        # cubic
        # From here on particles[part_id].v is new thermal velocity
        particles[part_id].v = c * exp(-Δt / τ) + sqrt(Ã) * xi_u + Δt / τ * N_i
    end


    for particle_range in particle_ranges(indexer), part_id in particle_range
        # From here on particles[part_id].v is new velocity
        particles[part_id].v = u_ave + particles[part_id].v
    end
    return nothing
end


end