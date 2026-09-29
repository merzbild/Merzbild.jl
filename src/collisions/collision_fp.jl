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



function check_nan_inf(A)
    return any(x -> isnan(x) || isinf(x), A)
end


mutable struct FPCubicDebug
    n::Int
    tau::Float64
    lambda::Float64
    norm_c::Float64
    norm_gamma::Float64
    N2::Float64
    Atilde::Float64
    u2::Float64
    u4_div_u2_2::Float64
    det_pi::Float64
    cond_A::Float64
    residual::Float64
    nlinear::Float64
    ngamma::Float64
    ncubic::Float64

    sqr_tau::Float64
    sqr_lambda::Float64
    sqr_norm_c::Float64
    sqr_norm_gamma::Float64
    sqr_N2::Float64
    sqr_Atilde::Float64
    sqr_u2::Float64
    sqr_u4_div_u2_2::Float64
    sqr_det_pi::Float64
    sqr_cond_A::Float64
    sqr_residual::Float64
    sqr_nlinear::Float64
    sqr_ngamma::Float64
    sqr_ncubic::Float64
end

FPCubicDebug() = FPCubicDebug(
    0,
    zeros(14)...,
    zeros(14)...
)

const debug = FPCubicDebug()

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

    local_w::Float64 = 0
    u_ave::Array{Float64} = zeros(3)

    # Moments
    u_0_ij::Array{Float64} = zeros(3, 3)
    u_2::Float64 = 0
    u_2_i::Array{Float64} = zeros(3)
    u_2_ij::Array{Float64} = zeros(3, 3)
    u_2_ijk::Array{Float64} = zeros(3, 3, 3)
    u_4::Float64 = 0
    u_4_i::Array{Float64} = zeros(3)

    lambda::Float64 = 0
    Pr::Float64 = 2.0/3.0

    for part_id in indexer.start1:indexer.end1
        u_ave += particles[part_id].v * particles[part_id].w
        local_w += particles[part_id].w
    end
    u_ave /= local_w

    for part_id in indexer.start1:indexer.end1
        w = particles[part_id].w
        c = particles[part_id].v - u_ave
        c2 = dot(c, c)

        u_2 += c2 * w
        u_4 += c2 * c2 * w
        for i in 1:3
            u_2_i[i] += c2 * c[i] * w
            u_4_i[i] += c2 * c2 * c[i] * w
            for j in 1:3
                u_0_ij[i, j] += c[i] * c[j] * w
                u_2_ij[i, j] += c2 * c[i] * c[j] * w
                for k in 1:3
                    u_2_ijk[i, j, k] += c2 * c[i] * c[j] * c[k] * w
                end
            end
        end
    end
    u_0_ij /= local_w
    u_2 /= local_w
    u_2_i /= local_w
    u_2_ij /= local_w
    u_2_ijk /= local_w
    u_4 /= local_w
    u_4_i /= local_w


    es_old = 0.5 * u_2
    τ = compute_relaxation_time(interaction, species_data, species, V, es_old, local_w)

    alpha = τ * u_2^4
    rho = local_w * species_data[species].mass / V
    p_ij = u_0_ij * rho
    p_deviatoric_ij = 0.5 * (p_ij + p_ij') - (tr(p_ij) / 3.0)*I
    lambda = - 1 / (alpha * rho^3) * abs(det(p_deviatoric_ij))



    A::Matrix{Float64} = zeros(9, 9)
    b::Vector{Float64} = zeros(9)
    begin # Construct Matrix
        W_mat = [2*u_2_i[1] 0 0;
        u_2_i[2] u_2_i[1] 0;
        u_2_i[3] 0 u_2_i[1];
        0 2*u_2_i[2] 0;
        0 u_2_i[3] u_2_i[2];
        0 0 2*u_2_i[3]]
        
        V_mat = [2*u_2_ij[1, 1] 2*u_2_ij[1, 2] 2*u_2_ij[1, 3] 0 0 0;
        u_2_ij[1, 2] u_2_ij[2, 2]+u_2_ij[1, 1] u_2_ij[2, 3] u_2_ij[1, 2] u_2_ij[1, 3] 0;
        u_2_ij[1, 3] u_2_ij[2, 3] u_2_ij[3, 3]+u_2_ij[1, 1] 0 u_2_ij[1, 2] u_2_ij[1, 3];
        0 2*u_2_ij[1, 2] 0 2*u_2_ij[2, 2] 2*u_2_ij[2, 3] 0;
        0 u_2_ij[1, 3] u_2_ij[1, 2] u_2_ij[2, 3] u_2_ij[3, 3]+u_2_ij[2, 2] u_2_ij[2, 3];
        0 0 2*u_2_ij[1, 3] 0 2*u_2_ij[2, 3] 2*u_2_ij[3, 3]]
        
        X_mat = (2 * [u_2_ijk[1, 1, 1]-u_0_ij[1, 1]*u_2_i[1] 2*(u_2_ijk[1, 1, 2]-u_0_ij[1, 1]*u_2_i[2]) u_2_ijk[1, 1, 3]-u_0_ij[1, 3]*u_2_i[1];
        2*(u_2_ijk[1, 1, 2]-u_0_ij[1, 1]*u_2_i[2]) 2*(u_2_ijk[1, 2, 2]-u_0_ij[1, 2]*u_2_i[2]) 2*(u_2_ijk[1, 2, 3]-u_0_ij[2, 3]*u_2_i[1]);
        2*(u_2_ijk[1, 1, 3]-u_0_ij[1, 1]*u_2_i[3]) 2*(u_2_ijk[1, 2, 3]-u_0_ij[1, 2]*u_2_i[3]) 2*(u_2_ijk[1, 3, 3]-u_0_ij[1, 3]*u_2_i[2]);
        u_2_ijk[1, 2, 2]-u_0_ij[1, 2]*u_2_i[2] u_2_ijk[2, 2, 2]-u_0_ij[2, 2]*u_2_i[2] u_2_ijk[2, 3, 3]-u_0_ij[2, 3]*u_2_i[2];
        2*(u_2_ijk[1, 2, 3]-u_0_ij[1, 2]*u_2_i[3]) 2*(u_2_ijk[2, 2, 3]-u_0_ij[2, 2]*u_2_i[3]) 2*(u_2_ijk[2, 3, 3]-u_0_ij[2, 2]*u_2_i[3]);
        u_2_ijk[1, 3, 3]-u_0_ij[1, 3]*u_2_i[3] u_2_ijk[2, 3, 3]-u_0_ij[2, 3]*u_2_i[3] u_2_ijk[3, 3, 3]-u_0_ij[3, 3]*u_2_i[3]]
        + [u_4_i[1]-u_2_i[1]*u_2 0 0;
        u_4_i[2]-u_2_i[2]*u_2 u_4_i[1]-u_2_i[1]*u_2 0;
        u_4_i[3]-u_2_i[3]*u_2 0 u_4_i[1]-u_2_i[1]*u_2;
        0 u_4_i[2]-u_2_i[2]*u_2 0;
        0 u_4_i[3]-u_2_i[3]*u_2 u_4_i[2]-u_2_i[2]*u_2;
        0 0 u_4_i[3]-u_2_i[3]*u_2])
        
        Y_mat = - 2 * u_2 * u_0_ij + 2 * u_2_ij + (u_4 - u_2^2) * I
        
        A = vcat(hcat(V_mat, W_mat), hcat(X_mat', Y_mat))

        Z_mat = -2 * lambda * [u_2_ij[1, 1], u_2_ij[1, 2], u_2_ij[1, 3], u_2_ij[2, 2], u_2_ij[2, 3], u_2_ij[3, 3]]
        
        R_mat = ((-2*Pr + 3) / τ * [u_2_i[1], u_2_i[2], u_2_i[3]]
        + lambda * [-3*u_4_i[1] + u_2*u_2_i[1] + 2*(u_0_ij[1, 1]*u_2_i[1] + u_0_ij[1, 2]*u_2_i[2] + u_0_ij[1, 3]*u_2_i[3]),
                    -3*u_4_i[2] + u_2*u_2_i[2] + 2*(u_0_ij[1, 2]*u_2_i[1] + u_0_ij[2, 2]*u_2_i[2] + u_0_ij[2, 3]*u_2_i[3]),
                    -3*u_4_i[3] + u_2*u_2_i[3] + 2*(u_0_ij[1, 3]*u_2_i[1] + u_0_ij[2, 3]*u_2_i[2] + u_0_ij[3, 3]*u_2_i[3])])

        b = vcat(Z_mat, R_mat)

    end
    x = A\b

    fp_c::Array{Float64} = zeros(3, 3)
    fp_gamma::Array{Float64} = zeros(3)
    fp_c[1, 1] = x[1]
    fp_c[1, 2] = fp_c[2, 1] = x[2]
    fp_c[1, 3] = fp_c[3, 1] = x[3]
    fp_c[2, 2] = x[4]
    fp_c[2, 3] = fp_c[3, 2] = x[5]
    fp_c[3, 3] = x[6]
    fp_gamma[1] = x[7]
    fp_gamma[2] = x[8]
    fp_gamma[3] = x[9]

    N_i::Array{Float64} = zeros(3)
    N_2::Float64 = 0.0
    for part_id in indexer.start1:indexer.end1
        w = particles[part_id].w
        c = particles[part_id].v - u_ave
        c2 = dot(c, c)

        N_i = τ*( fp_c[:, 1] * c[1] + fp_c[:, 2] * c[2] + fp_c[:, 3] * c[3] + fp_gamma[:] * (c2 - u_2)
                + lambda * (c[:] * c2 - u_2_i[:]))

        N_2 += dot(N_i, N_i) * w
    end
    N_2 /= local_w

    Ã = 2.0 / 3.0 * es_old * (1 - exp(-2 * Δt / τ)) - (Δt / τ)^2 * N_2 / 3.0
    BC_intermediate = (2.0 / 3.0 * es_old + N_2 * (Δt/τ)^2 / (3 * (exp(-2*Δt/τ) - 1)))
    B = τ^2 * BC_intermediate *(2*Δt/τ - (1 - exp(-Δt/τ))*(3 - exp(-Δt/τ)))
    C = τ * BC_intermediate * (1 - exp(-Δt/τ))^2



    u_2_new::Float64 = 0
    c_new::Array{Float64} = zeros(indexer.end1 - indexer.start1 + 1, 3)

    if length(collision_data_fp.xvel_rand) < indexer.n_local
        resize!(collision_data_fp.xvel_rand, indexer.n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.yvel_rand, indexer.n_local+DELTA_PARTICLES)
        resize!(collision_data_fp.zvel_rand, indexer.n_local+DELTA_PARTICLES)
    end
    sample_normal_rands!(rng, collision_data_fp, indexer.n_local)
    collision_data_fp.vel_ave = u_ave
    scale_norm_rands!(collision_data_fp, particles, indexer, local_w)


    for part_id in indexer.start1:indexer.end1
        i = part_id - indexer.start1 + 1

        c = particles[part_id].v - u_ave
        c2 = dot(c, c)
        
        xi_u = [collision_data_fp.xvel_rand[i], collision_data_fp.yvel_rand[i], collision_data_fp.zvel_rand[i]]

        N_i = τ*( fp_c[:, 1] * c[1] + fp_c[:, 2] * c[2] + fp_c[:, 3] * c[3] + fp_gamma[:] * (c2 - u_2)
                + lambda * (c[:] * c2 - u_2_i[:]))

        # linear
        # c_new[i, :] = c * exp(-Δt / τ) + sqrt(2*es_old * (1-exp(-2*Δt/τ))/3.0) * xi_u

        # cubic
        c_new[i, :] = c * exp(-Δt / τ) + sqrt(Ã) * xi_u + Δt / τ * N_i
        
        u_2_new += dot(c_new[i, :], c_new[i, :]) * particles[part_id].w
    end
    u_2_new /= local_w
    es_new = 0.5 * u_2_new

    c_scaling_factor = sqrt(es_old / es_new)

    for part_id in indexer.start1:indexer.end1
        i = part_id - indexer.start1 + 1
        particles[part_id].v = u_ave + c_new[i, :] # * c_scaling_factor
    end

    if cell == 50
        debug.tau += τ
        debug.lambda += lambda
        debug.norm_c += norm(fp_c)
        debug.norm_gamma += norm(fp_gamma)
        debug.N2 += N_2
        debug.Atilde += Ã
        debug.u2 += u_2
        debug.u4_div_u2_2 += u_4 / u_2^2
        debug.det_pi += det(p_deviatoric_ij)
        debug.cond_A += cond(A)
        debug.residual += norm(A*x - b) / norm(b)

        debug.sqr_tau += ( τ ) ^2
        debug.sqr_lambda += ( lambda ) ^2
        debug.sqr_norm_c += ( norm(fp_c) ) ^2
        debug.sqr_norm_gamma += ( norm(fp_gamma) ) ^2
        debug.sqr_N2 += ( N_2 ) ^2
        debug.sqr_Atilde += ( Ã ) ^2
        debug.sqr_u2 += ( u_2 ) ^2
        debug.sqr_u4_div_u2_2 += ( u_4 / u_2^2 ) ^2
        debug.sqr_det_pi += ( det(p_deviatoric_ij) ) ^2
        debug.sqr_cond_A += ( cond(A) ) ^2
        debug.sqr_residual += ( norm(A*x - b) / norm(b) ) ^2
        
        debug.n += 1

        println("tau       = ", debug.tau / debug.n, ", ", debug.sqr_tau / debug.n - debug.tau^2 / debug.n^2)
        println("lambda    = ", debug.lambda / debug.n, ", ", debug.sqr_lambda / debug.n - debug.lambda^2 / debug.n^2)
        println("norm(c)   = ", debug.norm_c / debug.n, ", ", debug.sqr_norm_c / debug.n - debug.norm_c^2 / debug.n^2)
        println("norm(gam) = ", debug.norm_gamma / debug.n, ", ", debug.sqr_norm_gamma / debug.n - debug.norm_gamma^2 / debug.n^2)
        println("N2        = ", debug.N2 / debug.n, ", ", debug.sqr_N2 / debug.n - debug.N2^2 / debug.n^2)
        println("Atilde    = ", debug.Atilde / debug.n, ", ", debug.sqr_Atilde / debug.n - debug.Atilde^2 / debug.n^2)
        println("u2        = ", debug.u2 / debug.n, ", ", debug.sqr_u2 / debug.n - debug.u2^2 / debug.n^2)
        println("u4/u2^2   = ", debug.u4_div_u2_2 / debug.n, ", ", debug.sqr_u4_div_u2_2 / debug.n - debug.u4_div_u2_2^2 / debug.n^2)
        println("det(pi)   = ", debug.det_pi / debug.n, ", ", debug.sqr_det_pi / debug.n - debug.det_pi^2 / debug.n^2)
        println("cond(A)   = ", debug.cond_A / debug.n, ", ", debug.sqr_cond_A / debug.n - debug.cond_A^2 / debug.n^2)
        println("residual  = ", debug.residual / debug.n, ", ", debug.sqr_residual / debug.n - debug.residual^2 / debug.n^2)

        linear_N2 = 0.0
        gamma_N2  = 0.0
        cubic_N2  = 0.0
        cross_N2  = 0.0

        for part_id in indexer.start1:indexer.end1
            w = particles[part_id].w

            c = particles[part_id].v - u_ave
            c2 = dot(c,c)

            N_linear = fp_c * c
            N_gamma  = fp_gamma * (c2 - u_2)
            N_cubic  = lambda * (c*c2 - u_2_i)

            linear_N2 += w * dot(N_linear, N_linear)
            gamma_N2  += w * dot(N_gamma, N_gamma)
            cubic_N2  += w * dot(N_cubic, N_cubic)
        end

        linear_N2 /= local_w
        gamma_N2  /= local_w
        cubic_N2  /= local_w

        debug.nlinear += linear_N2 * τ^2
        debug.ngamma += gamma_N2 * τ^2
        debug.ncubic += cubic_N2 * τ^2

        debug.sqr_nlinear += linear_N2 ^2 * τ^4
        debug.sqr_ngamma += gamma_N2 ^2 * τ^4
        debug.sqr_ncubic += cubic_N2 ^2 * τ^4

        println("Nlinear² = ", debug.nlinear / debug.n, ", ", debug.sqr_nlinear / debug.n - debug.nlinear^2 / debug.n^2)
        println("Ngamma²  = ", debug.ngamma / debug.n, ", ", debug.sqr_ngamma / debug.n - debug.ngamma^2 / debug.n^2)
        println("Ncubic²  = ", debug.ncubic / debug.n, ", ", debug.sqr_ncubic / debug.n - debug.ncubic^2 / debug.n^2)


        end
    end
end

# tau       = 4.392757078938857e-8, 1.7997063284834197e-17
# lambda    = -0.00321605470445884, 1.552423298728727e-5
# norm(c)   = 0.0057334907373170745, 4.988236418649662e-5
# norm(gam) = 1.0309903128438367, 2.650921464245731
# N2        = 0.000434762481290049, 4.9045077664753335e-6
# Atilde    = 4207.810804158987, 265951.180198092
# u2        = 281502.19283129985, 7.022535671084595e8
# u4/u2^2   = 1.6606996635621736, 0.008273063876746978
# det(pi)   = 1.2078879630460278e6, 3.266556598299399e13
# cond(A)   = 132022.56850986503, 1.2069697122567799e10
# residual  = 2.6267614246922707e-14, 3.8587159331804055e-28