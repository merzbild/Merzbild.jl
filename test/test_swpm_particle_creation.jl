@testset "SWPM particle creation with index_last > n_total" begin
    particles_data_path = joinpath(@__DIR__, "..", "data", "particles.toml")
    interaction_data_path = joinpath(@__DIR__, "..", "data", "vhs.toml")
    species_data = load_species_data(particles_data_path, "Ar")
    interaction_data = load_interaction_data(interaction_data_path, species_data)

    rng = StableRNG(1234)

    n1 = 50
    n2 = 200
    Fnum = 1e20
    V = 1.0
    Δt = 1e-7
    T0 = 300.0

    # one free slot, so creating 2 particles per collision requires a resize
    particles = ParticleVector(n1 + n2 + 1)
    pia = ParticleIndexerArray(2, 1)
    sample_particles_equal_weight!(rng, particles, pia, 1, 1, n1, species_data[1].mass, T0, Fnum,
                                   0.0, 1.0, 0.0, 1.0, 0.0, 1.0)
    sample_particles_equal_weight!(rng, particles, pia, 2, 1, n2, species_data[1].mass, T0, Fnum,
                                   0.0, 1.0, 0.0, 1.0, 0.0, 1.0)

    Merzbild.delete_batch_end!(particles, pia, 1, 1, n1)
    pia.contiguous[1] = false
    @test pia.n_total[1] == n2
    @test pia.index_last[1] == n1 + n2

    function cell_totals(particles, pia, cell)
        indexer = pia.indexer[cell, 1]
        w_tot = 0.0
        mom_tot = SVector{3,Float64}(0.0, 0.0, 0.0)
        for i in 0:indexer.n_local-1
            j = Merzbild.map_cont_index(indexer, i)
            w_tot += particles[j].w
            mom_tot += particles[j].w * particles[j].v
        end
        return w_tot, mom_tot
    end

    w0, mom0 = cell_totals(particles, pia, 2)

    collision_factors_swpm = create_collision_factors_swpm_array(pia, interaction_data, species_data, T0;
                                                                 mult_factor=2.0)
    collision_data = CollisionData()

    swpm!(rng, collision_factors_swpm[1, 1, 2], collision_data, interaction_data, particles, pia, 2, 1,
          1.0, Δt, V)

    n_performed = collision_factors_swpm[1, 1, 2].n_coll_performed
    @test n_performed > 0
    @test pia.n_total[1] == n2 + 2 * n_performed
    @test pia.indexer[2, 1].n_local == n2 + 2 * n_performed
    @test pia.index_last[1] == n1 + n2 + 2 * n_performed
    @test length(particles) >= pia.index_last[1]
    @test check_pia_is_correct(pia, 1) == (true, 0)
    @test check_unique_index(particles, pia, 1) == (true, 0)

    w1, mom1 = cell_totals(particles, pia, 2)
    @test isapprox(w1, w0, rtol=1e-12)
    @test norm(mom1 - mom0) <= 1e-10 * w0 * sqrt(k_B * T0 / species_data[1].mass)
end
