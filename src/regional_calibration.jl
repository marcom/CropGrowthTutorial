#########################################################################
# calibration against the regional yields used by Persefone's validation #
#########################################################################
#
# Persefone (https://persefone-model.eu) runs AquaCrop per region with the
# region's weather, the regional median DWD sowing date, the soils of the
# region's arable land (area-weighted), a 5 m soil profile and the full weather
# record as reference climate (`src/crop/aquacrop.jl` there). The functions
# below fit the biomass/yield parameters with exactly that set-up, over many
# seasons, against the official district yields aggregated to the region.
#
# The data come from a Persefone checkout given by ENV["PERSEFONE_ROOT"]:
# `data/regions/<region>/weather.csv` and the tables that its fetch scripts
# write to `tmp/validation-data/` (yields, phenology, region soils).

"""
Dry-matter fraction of the official yields, as in Persefone's validation
(`analysis/crop_validation/figures.jl`, `DM_FRACTION`): grain at 14 % and rape
at 9 % moisture; silage maize is whole-plant fresh matter standardised to 35 % DM.
"""
const DM_FRACTION = Dict("winter_wheat" => 0.86, "winter_barley" => 0.86,
                         "winter_rape" => 0.91, "silage_maize" => 0.35)

"Persefone region of each phenology station of `cap4gi_stations.csv`."
const STATION_REGION = Dict("Eichsfeld" => "eichsfeld", "Jena" => "jena",
                            "Thuringer_Becken" => "thueringer_becken", "Bodensee" => "bodensee",
                            "Hohenlohe" => "hohenlohe", "Oberrhein" => "oberrhein")

"Persefone crop name (yield tables) and DWD crop name (phenology tables) of each crop type."
const PERSEFONE_CROP = Dict("winter_wheat" => "WinterWheat", "winter_barley" => "WinterBarley",
                            "winter_rape" => "WinterRape", "silage_maize" => "SilageMaize")
const PHENOLOGY_CROP = Dict("winter_wheat" => "WinterWheat", "winter_barley" => "WinterBarley",
                            "winter_rape" => "WinterRape", "silage_maize" => "Maize")

"AquaCrop soil profile depth (m) used by Persefone."
const SOIL_DEPTH = 5.0
"Soils below this share of the region's arable land are left out of the fit (shares renormalised)."
const MIN_SOIL_SHARE = 0.05

"Log every single season run (`ENV[\"CALIB_VERBOSE\"] = 1`), to find where a run hangs."
verbose() = get(ENV, "CALIB_VERBOSE", "0") == "1"

"Timestamped progress message, flushed at once (long runs write to log files)."
progress(msg...) = (println(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), "  ", msg...); flush(stdout))

persefone_root() = get(ENV, "PERSEFONE_ROOT") do
    error("set ENV[\"PERSEFONE_ROOT\"] to a Persefone checkout with tmp/validation-data/")
end
validation_data(parts...) = joinpath(persefone_root(), "tmp", "validation-data", parts...)

"Last day of a season (harvest year), as in Persefone's validation."
season_end(crop_type, season) = crop_type == "silage_maize" ? Date(season, 11, 30) : Date(season, 9, 30)

"""
    df = get_regional_climate(region)

daily weather of a Persefone region (the complete record, no gaps allowed)
"""
function get_regional_climate(region)
    cols = [:date, :precipitation, :max_temperature, :min_temperature, :potential_evapotranspiration]
    df = CSV.read(joinpath(persefone_root(), "data", "regions", region, "weather.csv"), DataFrame;
                  missingstring = "NA", select = cols, dateformat = DateFormat("yyyy-mm-dd"))
    # reference evapotranspiration starts in 1992 (as in `get_climate_data`)
    filter!(row -> row.date >= Date(1992, 1, 1), df)
    any(c -> any(ismissing, df[!, c]), cols) && error("Missing weather values for region $region")
    return disallowmissing(df)
end

"""
    yields = get_regional_yields_dm(region, crop_type)

official yields of a region in t dry matter/ha by harvest year: district yields
area-weighted over the region's districts, as in Persefone's validation
"""
function get_regional_yields_dm(region, crop_type)
    y = CSV.read(validation_data("yields", "regional_yields.csv"), DataFrame; types = Dict(:district_code => String))
    d = CSV.read(validation_data("yields", "region_districts.csv"), DataFrame; types = Dict(:district_code => String))
    y = y[(y.region .== region) .& (y.crop .== PERSEFONE_CROP[crop_type]) .& .!ismissing.(y.yield_dt_ha), :]
    y = innerjoin(y, d[d.region .== region, [:district_code, :area_share]], on = :district_code)
    g = combine(groupby(y, :year), [:area_share, :yield_dt_ha] => ((w, x) -> sum(w .* x) / sum(w)) => :dt_ha)
    return Dict(r.year => r.dt_ha / 10 * DM_FRACTION[crop_type] for r in eachrow(g))
end

"""
    sowing = get_regional_sowing(region, crop_type)

regional median DWD sowing date by harvest year (the date Persefone's validation sows on)
"""
function get_regional_sowing(region, crop_type)
    df = CSV.read(validation_data("phenology", "regional_phenology_summary.csv"), DataFrame)
    df = df[(df.region .== region) .& (df.crop .== PHENOLOGY_CROP[crop_type]) .& (df.phase .== "sowing"), :]
    return Dict(r.season => Date(r.median_date) for r in eachrow(df))
end

"""
    soils = get_regional_soils(region)

soils of the region's arable land with at least `MIN_SOIL_SHARE`, as (soil, renormalised share)
"""
function get_regional_soils(region)
    df = CSV.read(validation_data("region_soils.csv"), DataFrame)
    df = df[(df.region .== region) .& .!in.(df.soil, Ref(["nosoil", "nosoildata"])) .&
            (df.share .>= MIN_SOIL_SHARE), :]
    return [(r.soil, r.share / sum(df.share)) for r in eachrow(df)]
end

"""
    out = run_persefone_season(soil_type, crop_name, crop_dict, sowdate, enddate, clim_df)

one AquaCrop season set up as in Persefone: sown and started on `sowdate`, run to
`enddate`, full weather record as reference climate, 5 m soil profile. Returns
(dry_yield, biomass, matured) in t/ha at the end, or `nothing` if AquaCrop fails.
"""
function run_persefone_season(soil_type, crop_name, crop_dict, sowdate, enddate, clim_df)
    kwargs = (runtype = NoFileRun(),
              Simulation_DayNr1 = sowdate, Simulation_DayNrN = enddate,
              Crop_Day1 = sowdate, Crop_DayN = enddate,
              soil_type = soil_type, crop_type = crop_name,
              InitialClimDate = clim_df.date[1],
              Tmin = clim_df.min_temperature, Tmax = clim_df.max_temperature,
              ETo = clim_df.potential_evapotranspiration, Rain = clim_df.precipitation,
              soil_layers = Dict("Thickness" => SOIL_DEPTH),
              crop = crop_dict)
    cropfield, all_ok = start_cropfield(; kwargs...)
    all_ok.logi || return nothing
    # AquaCrop converts GDDaysToHIo to days from the weather record; if the record ends
    # first, dHIdt is undefined (< 0) and `season_run!` loops forever (AquaCrop.jl 1.0.0,
    # `harvest_index_growth_coefficient`)
    if cropfield.gvars[:crop].dHIdt < 0
        @warn "$crop_name sown $sowdate: weather record too short for GDDaysToHIo, season counted as failed"
        return nothing
    end
    season_run!(cropfield)
    last = cropfield.dayout[end, :]
    return (dry_yield = last["Y(dry)"].val, biomass = last["Biomass"].val, matured = last["Stage"] == 0)
end

"""
    set_silage_harvest_index!(crop_dict)

Silage maize: let the harvest index build up from flowering to the (silage)
harvest, `GDDaysToHIo = GDDaysToHarvest - GDDaysToFlowering`.

AquaCrop's default maize builds it over 750 GDD after flowering (grain maize),
but the harvest calibrated to DWD silage harvest dates comes ~250 GDD after
flowering. AquaCrop converts that 750 GDD to days from the weather record, so
it needs weather ~300 days after sowing: for the last sowing year of the record
it gets no value and AquaCrop.jl 1.0.0 then hangs (see `run_persefone_season`).
The biomass, which is what is fitted and used for silage maize, does not depend
on the harvest index (maize WPy = 100 %: same water productivity during yield formation).
"""
function set_silage_harvest_index!(crop_dict)
    crop_dict["GDDaysToHIo"] = crop_dict["GDDaysToHarvest"] - crop_dict["GDDaysToFlowering"]
    return crop_dict
end

"""
    set_winter_rape_cold_tolerance!(crop_dict)

Winter rape: pollination cold stress only below 5 °C minimum air temperature
(`Tcold`, as AquaCrop's wheat and barley) instead of 10 °C.

AquaCrop's rapeseed defaults (Australian canola) set `Tcold = 10`. German winter
rape flowers in April, when nights below 10 °C are normal, so AquaCrop counted
pollination failures in most years: the harvest index collapsed in some seasons
(Jena 2007: 0.1 t/ha, 2020: 1.2 t/ha against ~3 t/ha observed) and the yields
did not follow the observed years. With 5 °C these collapses disappear (check of
the Jena seasons 2005-2024, 2026-10-16); a base temperature of 5 °C instead of 0 °C
for the phenology was tested too and made the flowering dates worse.
"""
function set_winter_rape_cold_tolerance!(crop_dict)
    crop_dict["Tcold"] = 5
    return crop_dict
end

"""
    seasons = regional_seasons(region, crop_type, years)

harvest years of `years` with both an observed yield and a regional sowing date,
as (season, sowdate, enddate, observed t DM/ha)
"""
function regional_seasons(region, crop_type, years)
    yields, sowing = get_regional_yields_dm(region, crop_type), get_regional_sowing(region, crop_type)
    return [(season = s, sowdate = sowing[s], enddate = season_end(crop_type, s), observed = yields[s])
            for s in years if haskey(yields, s) && haskey(sowing, s)]
end

"""
    simulated = simulate_regional(crop_name, crop_dict, var_name, seasons, soils, clim_df)

area-weighted simulated dry yield (`:Yield`) or biomass (`:Biomass`) for each season,
`missing` where AquaCrop fails or a grain crop does not mature by the end of the season
(Persefone does not harvest it); unmatured silage maize counts with its biomass at the
season end (Persefone's latest harvest date)
"""
function simulate_regional(crop_name, crop_dict, var_name, seasons, soils, clim_df)
    map(seasons) do s
        total = 0.0
        for (soil, share) in soils
            verbose() && progress("  season $(s.season), $soil")
            out = run_persefone_season(soil, crop_name, crop_dict, s.sowdate, s.enddate, clim_df)
            isnothing(out) && return missing
            # Persefone harvests silage maize by its latest harvest date (30 November,
            # the season end here) even if unmatured, so its biomass then counts; an
            # unmatured grain crop is not harvested in Persefone and counts as missing.
            !out.matured && var_name == :Yield && return missing
            total += share * (var_name == :Yield ? out.dry_yield : out.biomass)
        end
        total
    end
end

"""
    calibrate_regional_biomass_yield_parameters!(crop_dict, crop_name, var_name, seasons, soils, clim_df; kw...)

fit the biomass/yield parameters (same parameters and bounds as
`calibrate_biomass_yield_parameters!`) to all `seasons` at once: minimises the
mean squared error of the area-weighted simulated value against the observed
regional yield. Returns the fitted value per season.
"""
function calibrate_regional_biomass_yield_parameters!(crop_dict, crop_name, var_name, seasons, soils, clim_df; kw...)
    @assert var_name in [:Biomass, :Yield] "var_name should be either :Biomass or :Yield"
    crop = AquaCrop.RepCrop()
    AquaCrop.set_crop!(crop, crop_name; aux = nothing)
    pars = biomass_yield_parameter_bounds(crop, crop_dict, var_name)
    observed = [s.observed for s in seasons]
    neval = 0
    function get_val(x, p)
        t = @elapsed sim = simulate_regional(crop_name, trial_crop_dict(x, p, crop, crop_dict, var_name),
                                             var_name, seasons, soils, clim_df)
        # a season that is not harvested (fails, or unmatured grain crop) counts as a total loss
        mse = mean((coalesce.(sim, 0.0) .- observed) .^ 2)
        neval += 1
        progress("evaluation $neval: mse $(round(mse, digits = 3)), $(count(ismissing, sim)) seasons not harvested, ",
                 "$(round(t, digits = 1)) s, x = $(round.(x, sigdigits = 4))")
        return mse
    end
    u = solve_bounded(get_val, pars; kw...)
    apply_solution!(crop_dict, u, pars, crop, var_name)
    return simulate_regional(crop_name, crop_dict, var_name, seasons, soils, clim_df)
end
