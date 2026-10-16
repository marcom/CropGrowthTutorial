###############
# DESCRIPTION #
###############
"""
    Calibrate the AquaCrop crop parameters for Persefone's regions.

    For each station of `STATION_REGION` and each crop:
    1. phenology from the station's DWD records (as `calibrate_all_stations_all_crops.jl`);
    2. canopy and roots;
    3. biomass/yield parameters fitted over all training seasons at once, with
       Persefone's AquaCrop set-up (regional weather, regional median sowing date,
       area-weighted soils of the region's arable land, 5 m profile) against the
       official regional yields in dry matter (silage maize: whole-plant biomass).

    Usage (from the project root, Persefone checkout with tmp/validation-data/):

        PERSEFONE_ROOT=<persefone> julia --project=. scripts/calibrate_persefone_regions.jl [OUTDIR] [station[:crop_type]...]

    e.g. `Eichsfeld:winter_wheat` fits one crop of one station (to run fits as parallel processes).

    Writes `<region>/<crop>.toml` (Persefone's file names) and `<region>/<crop>_seasons.csv`
    (observed and simulated value per season, fit and test years) to OUTDIR
    (default `tmp/sims-persefone`, git-excluded; not committed).
"""
#########
# SETUP #
#########
using DrWatson
@quickactivate "CropGrowthTutorial"

using AquaCrop
using CropGrowthTutorial
using CSV
using Dates
using DataFrames

const progress = CropGrowthTutorial.progress

"""Harvest years used for fitting and for the independent test. `CALIB_TEST_YEARS`
(comma-separated, e.g. `2007,2010,2013,2016,2019,2022`) selects other test years: the
default block split confounds the test error with the yield trend and the warmer, drier
recent years, so interleaved splits are compared with it."""
const ALL_YEARS = 2005:2024
const TEST_YEARS = haskey(ENV, "CALIB_TEST_YEARS") ? parse.(Int, split(ENV["CALIB_TEST_YEARS"], ",")) : 2017:2024
const FIT_YEARS = setdiff(ALL_YEARS, TEST_YEARS)
"Years as `first-last` if contiguous, else as a list."
years_string(y) = y == first(y):last(y) ? "$(first(y))-$(last(y))" : join(y, ",")
"Optimiser settings (fixed seed for reproducibility)."
const MAXITERS = parse(Int, get(ENV, "CALIB_MAXITERS", "200"))
const RNG_SEED = 1234

"Persefone's parameter file name of each crop type (`data/crops/aquacrop/regions/<region>/`)."
const PERSEFONE_FILE = Dict("winter_wheat" => "winter_wheat", "winter_barley" => "winter_barley",
                            "winter_rape" => "winter_rape", "silage_maize" => "maize")

########
# MAIN #
########
function main(args = ARGS)
    outdir = abspath(isempty(args) ? projectdir("tmp", "sims-persefone") : args[1])
    jobs = length(args) > 1 ? args[2:end] : sort(collect(keys(CropGrowthTutorial.STATION_REGION)))
    selected = Dict{String,Vector{String}}()
    for j in jobs
        station, crop = occursin(":", j) ? split(j, ":") : (j, "")
        push!(get!(selected, station, String[]), crop)
    end
    progress("jobs: ", join(jobs, " "), ", maxiters $MAXITERS, output $outdir, ",
             "fit years ", years_string(FIT_YEARS), ", test years ", years_string(TEST_YEARS))
    stations_df = CropGrowthTutorial.get_phenology_stations()
    general_crop_data_df = CropGrowthTutorial.get_crop_parameters()
    commit = readchomp(`git -C $(projectdir()) rev-parse --short HEAD`)

    for (station_name, crops) in selected
        region = CropGrowthTutorial.STATION_REGION[station_name]
        clim_df = CropGrowthTutorial.get_regional_climate(region)
        soils = CropGrowthTutorial.get_regional_soils(region)
        mkpath(joinpath(outdir, region))
        progress("=== ", station_name, " -> ", region, ", soils ", soils)

        for roww in eachrow(general_crop_data_df)
            crop_type, crop_name = roww.crop_type, roww.aquacrop_name
            ("" in crops || crop_type in crops) || continue
            silage = startswith(crop_type, "silage")
            fit_type = silage ? :Biomass : :Yield
            sowing_phase, harvest_phase = 10, silage ? 39 : 24
            progress("### ", crop_type, ": phenology")

            phenology_raw_df = CropGrowthTutorial.get_crop_phenology_data(crop_type, station_name)
            if isnothing(phenology_raw_df) || !issubset([sowing_phase, harvest_phase], phenology_raw_df.phase_id)
                progress("WARNING: not enough phenology data, skipping")
                continue
            end
            kw = (crop_dict = Dict{String,Any}("PlantingDens" => roww.plantingdens),)

            # 1.-2. phenology, canopy and roots (station records, regional weather)
            crop_dict, phenology_df = CropGrowthTutorial.calibrate_phenology_parameters(
                phenology_raw_df, crop_name, clim_df, sowing_phase, harvest_phase; kw...)
            if isnothing(phenology_df)
                progress("WARNING: not enough phenology data, skipping")
                continue
            end
            progress(crop_type, ": canopy and roots")
            CropGrowthTutorial.calibrate_canopy_root_parameters!(crop_dict, crop_name)
            # silage maize is cut ~250 GDD after flowering, not at grain maturity
            silage && CropGrowthTutorial.set_silage_harvest_index!(crop_dict)
            # German winter rape flowers in April: AquaCrop's canola cold limit of 10 °C fails its pollination
            crop_type == "winter_rape" && CropGrowthTutorial.set_winter_rape_cold_tolerance!(crop_dict)

            # 3. biomass/yield over all training seasons
            progress(crop_type, ": biomass/yield fit")
            fit = CropGrowthTutorial.regional_seasons(region, crop_type, FIT_YEARS)
            test = CropGrowthTutorial.regional_seasons(region, crop_type, TEST_YEARS)
            if length(fit) < 5
                progress("WARNING: only $(length(fit)) seasons with yields, skipping")
                continue
            end
            t = @elapsed sim_fit = CropGrowthTutorial.calibrate_regional_biomass_yield_parameters!(
                crop_dict, crop_name, fit_type, fit, soils, clim_df; maxiters = MAXITERS, rng_seed = RNG_SEED)
            progress(crop_type, ": test years")
            sim_test = CropGrowthTutorial.simulate_regional(crop_name, crop_dict, fit_type, test, soils, clim_df)
            progress(crop_type, ": fitted in $(round(t / 60, digits = 1)) min: ",
                    Dict(k => crop_dict[k] for k in ("WP", "HI", "GDtranspLow", "GDDCGC", "GDDCDC") if haskey(crop_dict, k)))

            write_seasons(joinpath(outdir, region, PERSEFONE_FILE[crop_type] * "_seasons.csv"),
                          fit, sim_fit, test, sim_test, fit_type)
            head = "Crop fited: crop_type=$crop_type station_name=$station_name region=$region " *
                   "soils=" * join(["$s:$(round(w, digits = 3))" for (s, w) in soils], ",") *
                   " phenology canopy $(lowercase(string(fit_type))) calibration against regional " *
                   "yields in t DM/ha, harvest years $(years_string(FIT_YEARS)), Persefone set-up " *
                   "(CropGrowthTutorial $commit, maxiters=$MAXITERS, seed=$RNG_SEED)"
            crop = AquaCrop.RepCrop()
            AquaCrop.set_crop!(crop, crop_name; aux = crop_dict)
            AquaCrop.save_crop(joinpath(outdir, region, PERSEFONE_FILE[crop_type] * ".toml"), crop, head)
            progress("saved ", crop_type, " for ", region)
        end
    end
end

"Observed and simulated value per season, for the fit and the test years."
function write_seasons(path, fit, sim_fit, test, sim_test, fit_type)
    rows = [(; s.season, period = p, sowing = s.sowdate, observed_t_dm_ha = s.observed,
             simulated_t_dm_ha = v, variable = fit_type == :Yield ? "dry grain yield" : "above-ground biomass")
            for (p, seasons, sims) in (("fit", fit, sim_fit), ("test", test, sim_test))
            for (s, v) in zip(seasons, sims)]
    CSV.write(path, DataFrame(rows))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
