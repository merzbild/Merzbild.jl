# include("../../src/Merzbild.jl")

using Merzbild
using Random
using TimerOutputs

isdir("scratch/data") || error("Output directory `scratch/data` does not exist (the path is relative to the working directory). Create it, e.g. with `mkdir -p scratch/data`.")

function run(seed, T_wall, v_wall, L, ndens, nx, ppc, Δt, output_freq, n_timesteps, avg_start)
    reset_timer!()

    Random.seed!(seed)
    rng::Xoshiro = Xoshiro(seed)

    # load particle and interaction data
    particles_data_path = joinpath(MERZBILD_DATA_PATH, "particles.toml")
    species_data = load_species_data(particles_data_path, "Ar")
    interaction_data_path = joinpath(MERZBILD_DATA_PATH, "vhs.toml")
    interaction_data::Array{Interaction, 2} = load_interaction_data(interaction_data_path, species_data)

    # create our grid and BCs
    grid = Grid1DUniform(L, nx)
    bc_list = (FullyDiffuseBC1D(1, species_data, T_wall[1], [0.0, v_wall[1], 0.0]),
               FullyDiffuseBC1D(1, species_data, T_wall[2], [0.0, v_wall[2], 0.0]))

    # init particle vector, particle indexer, grid particle sorter
    n_particles = ppc * nx
    particles = particles = [ParticleVector{1}(n_particles)]
    pia = ParticleIndexerArray(grid.n_cells, 1)
    gridsorter = GridSortInPlace(grid, n_particles)

    # sample particles
    # Fnum * ppc = Np in cell = ndens * V_cell
    Fnum = grid.cells[1].V * ndens / ppc
    @timeit "sampling" sample_particles_equal_weight!(rng, grid, particles[1], pia, 1,
                                                      species_data, ndens, 0.5*(T_wall[1] + T_wall[2]), Fnum)

    # create collision structs
    collision_data_fp = CollisionDataFP(ppc * 2)
    
    # create struct for computation of physical properties
    phys_props = PhysProps(pia)

    # create second struct for averaging of physical properties
    phys_props_avg = PhysProps(pia)

    # create struct for netCDF output
    ds = NCDataHolder(out_folder * sim_name * ".nc", species_data, phys_props)

    # create struct for second netCDF, this one is for time-averaged 
    ds_avg = NCDataHolder(out_folder * sim_name * "_avg.nc",
                          species_data, phys_props)

    # compute and write data at t=0
    compute_props!(particles, pia, species_data, phys_props)
    write_netcdf(ds, phys_props, 0)
    write_grid(out_folder * sim_name * "_grid.nc", grid)

    n_avg = n_timesteps - avg_start + 1
    
    index_inv_map = zeros(Int64, n_particles)

    for t in 1:n_timesteps
        if t % 1000 == 0
            println(t)
        end

        # collide particles
        for cell in 1:grid.n_cells
            @timeit "collide" fp_linear!(rng, collision_data_fp, interaction_data[1, 1], particles[1], pia, cell, 1, species_data, Δt, grid.cells[cell].V)
        end

        # convect particles
        @timeit "convect" convect_particles!(rng, grid, bc_list, particles[1], pia, 1, species_data, Δt)

        # sort particles
        @timeit "sort" sort_particles!(gridsorter, grid, particles[1], pia, 1)

        if t%10 == 0
            @timeit "restore ordering" restore_particle_ordering!(particles[1], index_inv_map)
        end

        # compute props and do I/O

        if (t < avg_start)
            if (t % output_freq == 0)
                @timeit "props compute" compute_props_sorted!(particles, pia, species_data, phys_props)
            end
        else
            @timeit "props compute" compute_props_sorted!(particles, pia, species_data, phys_props)
            avg_props!(phys_props_avg, phys_props, n_avg)
        end


        if (t % output_freq == 0)
            @timeit "I/O" write_netcdf(ds, phys_props, t)
        end
    end

    @timeit "I/O" write_netcdf(ds_avg, phys_props_avg, n_timesteps)

    close_netcdf(ds)
    close_netcdf(ds_avg)

    print_timer()
end

const T_wall = [300.0, 600.0]
const v_wall = [-500.0, 500.0]
const L = 5e-4
const ndens = 5e22
const nx = 50
const ppc = 1000
const Δt = 2.59e-9
const output_freq = 1000
const n_timesteps = 50000
const avg_start = 14000


const seed = 84729

run(seed, T_wall, v_wall, L, ndens, nx, ppc, Δt, output_freq, n_timesteps, avg_start)