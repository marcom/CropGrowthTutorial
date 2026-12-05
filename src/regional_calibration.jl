# Calibration against regional yields with Persefone's AquaCrop set-up: regional
# weather, median DWD sowing date, area-weighted soils of the arable land, 5 m soil
# profile, full weather record as reference climate. Data come from the Persefone
# checkout in ENV["PERSEFONE_ROOT"]: `data/regions/` and `data/crop_validation/downloads/`
# (the observations of Persefone's crop validation).

"Dry-matter fraction of the official yields (silage maize: whole plant at 35 % DM)."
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

"Timestamped progress message."
progress(msg...) = (println(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), "  ", msg...); flush(stdout))

persefone_root() = get(ENV, "PERSEFONE_ROOT") do
    error("set ENV[\"PERSEFONE_ROOT\"] to a Persefone checkout with data/crop_validation/downloads/")
end
validation_data(parts...) = joinpath(persefone_root(), "data", "crop_validation", "downloads", parts...)

"Last day of a season (harvest year)."
season_end(crop_type, season) = crop_type == "silage_maize" ? Date(season, 11, 30) : Date(season, 9, 30)

"Daily weather of a Persefone region (no gaps allowed)."
function get_regional_climate(region)
    cols = [:date, :precipitation, :max_temperature, :min_temperature, :potential_evapotranspiration]
    df = CSV.read(joinpath(persefone_root(), "data", "regions", region, "weather.csv"), DataFrame;
                  missingstring = "NA", select = cols, dateformat = DateFormat("yyyy-mm-dd"))
    # reference evapotranspiration starts in 1992 (as in `get_climate_data`)
    filter!(row -> row.date >= Date(1992, 1, 1), df)
    any(c -> any(ismissing, df[!, c]), cols) && error("Missing weather values for region $region")
    return disallowmissing(df)
end

"Official yields of a region (t DM/ha) by harvest year, area-weighted over its districts."
function get_regional_yields_dm(region, crop_type)
    y = CSV.read(validation_data("yields", "regional_yields.csv"), DataFrame; types = Dict(:district_code => String))
    d = CSV.read(validation_data("yields", "region_districts.csv"), DataFrame; types = Dict(:district_code => String))
    y = y[(y.region .== region) .& (y.crop .== PERSEFONE_CROP[crop_type]) .& .!ismissing.(y.yield_dt_ha), :]
    y = innerjoin(y, d[d.region .== region, [:district_code, :area_share]], on = :district_code)
    g = combine(groupby(y, :year), [:area_share, :yield_dt_ha] => ((w, x) -> sum(w .* x) / sum(w)) => :dt_ha)
    return Dict(r.year => r.dt_ha / 10 * DM_FRACTION[crop_type] for r in eachrow(g))
end

"Regional median DWD sowing date by harvest year."
function get_regional_sowing(region, crop_type)
    df = CSV.read(validation_data("phenology", "regional_phenology_summary.csv"), DataFrame)
    df = df[(df.region .== region) .& (df.crop .== PHENOLOGY_CROP[crop_type]) .& (df.phase .== "sowing"), :]
    return Dict(r.season => Date(r.median_date) for r in eachrow(df))
end

"Soils of the region's arable land as (soil, renormalised share)."
function get_regional_soils(region)
    df = CSV.read(validation_data("region_soils.csv"), DataFrame)
    df = df[(df.region .== region) .& .!in.(df.soil, Ref(["nosoil", "nosoildata"])) .&
            (df.share .>= MIN_SOIL_SHARE), :]
    return [(r.soil, r.share / sum(df.share)) for r in eachrow(df)]
end

"""
One AquaCrop season as in Persefone, from `sowdate` to `enddate`.
Return (dry_yield, biomass, matured) in t/ha, or `nothing` if AquaCrop fails.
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
    # If the weather record ends before GDDaysToHIo, dHIdt < 0 and AquaCrop.jl 1.0.0 hangs.
    if cropfield.gvars[:crop].dHIdt < 0
        @warn "$crop_name sown $sowdate: weather record too short for GDDaysToHIo, season counted as failed"
        return nothing
    end
    season_run!(cropfield)
    last = cropfield.dayout[end, :]
    return (dry_yield = last["Y(dry)"].val, biomass = last["Biomass"].val, matured = last["Stage"] == 0)
end

"""
Silage maize: build the harvest index from flowering to the silage harvest (~250 GDD)
instead of AquaCrop's 750 GDD for grain maize, which needs weather beyond the record
in the last year. The fitted biomass does not depend on it (maize WPy = 100 %).
"""
function set_silage_harvest_index!(crop_dict)
    crop_dict["GDDaysToHIo"] = crop_dict["GDDaysToHarvest"] - crop_dict["GDDaysToFlowering"]
    return crop_dict
end

"""
Winter rape: pollination cold stress below 5 °C (`Tcold`, as wheat and barley) instead
of AquaCrop's canola default of 10 °C. German rape flowers in April, and with 10 °C the
harvest index collapsed in many seasons (Jena 2007: 0.1 t/ha against ~3 t/ha observed).
"""
function set_winter_rape_cold_tolerance!(crop_dict)
    crop_dict["Tcold"] = 5
    return crop_dict
end

"Harvest years with an observed yield and a sowing date, as (season, sowdate, enddate, observed)."
function regional_seasons(region, crop_type, years)
    yields, sowing = get_regional_yields_dm(region, crop_type), get_regional_sowing(region, crop_type)
    return [(season = s, sowdate = sowing[s], enddate = season_end(crop_type, s), observed = yields[s])
            for s in years if haskey(yields, s) && haskey(sowing, s)]
end

"""
Area-weighted simulated dry yield (`:Yield`) or biomass (`:Biomass`) per season, or
`missing` if AquaCrop fails or a grain crop does not mature (Persefone does not harvest
it). Unmatured silage maize is harvested at the season end, as in Persefone.
"""
function simulate_regional(crop_name, crop_dict, var_name, seasons, soils, clim_df)
    map(seasons) do s
        total = 0.0
        for (soil, share) in soils
            out = run_persefone_season(soil, crop_name, crop_dict, s.sowdate, s.enddate, clim_df)
            isnothing(out) && return missing
            !out.matured && var_name == :Yield && return missing
            total += share * (var_name == :Yield ? out.dry_yield : out.biomass)
        end
        total
    end
end

"""
Fit the biomass/yield parameters to all `seasons` at once (mean squared error against
the regional yields). Return the fitted value per season.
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
    merge!(crop_dict, trial_crop_dict(u, pars, crop, crop_dict, var_name))
    return simulate_regional(crop_name, crop_dict, var_name, seasons, soils, clim_df)
end
