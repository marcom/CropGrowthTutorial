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

# ---------------------------------------------------------------------------
# Multi-station phenology, physiological baselines, and invariant stages (v2)
# ---------------------------------------------------------------------------

const ALL_REGIONS = ["bodensee", "eichsfeld", "hohenlohe", "jena",
                     "nordsachsen", "oberrhein", "thueringer_becken"]

const MAX_HARVEST_MONTH_DAY = Dict(
    "winter_barley" => (8, 15),
    "winter_rape" => (8, 31),
    "winter_wheat" => (9, 15),
    "silage_maize" => (10, 31),
)

const FARM_SOW_MONTH_DAY = Dict(
    "winter_rape" => (8, 22),
    "winter_barley" => (9, 22),
    "winter_wheat" => (10, 8),
    "silage_maize" => (4, 22),
)

const DWD_CROP_FILES = Dict(
    "winter_wheat" => ("PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Winterweizen_1925_2024_hist.txt",
                       "PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Winterweizen_akt.txt"),
    "winter_barley" => ("PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Wintergerste_1926_2024_hist.txt",
                        "PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Wintergerste_akt.txt"),
    "winter_rape" => ("PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Winterraps_1934_2024_hist.txt",
                      "PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Winterraps_akt.txt"),
    "silage_maize" => ("PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Mais_1936_2024_hist.txt",
                       "PH_Jahresmelder_Landwirtschaft_Kulturpflanze_Mais_akt.txt"),
)

const ANTHESIS_OFFSET_GDD = Dict(
    "winter_wheat" => 100,
    "winter_barley" => 60,
    "winter_rape" => 0,
    "silage_maize" => 0,
)

const DEFAULT_FLOWERING_GDD = Dict(
    "winter_wheat" => 180,
    "winter_barley" => 150,
    "winter_rape" => 360,
    "silage_maize" => 180,
)

const DEFAULT_HIO_GDD = Dict(
    "winter_wheat" => 1100,
    "winter_barley" => 700,
    "winter_rape" => 1100,
    "silage_maize" => 750,
)

maxharvestdate(crop_type, season) = Date(season, MAX_HARVEST_MONTH_DAY[crop_type]...)

function farmsowdate(crop_type, season)
    m, d = FARM_SOW_MONTH_DAY[crop_type]
    yr = crop_type == "silage_maize" ? season : season - 1
    return Date(yr, m, d)
end

const AQUACROP_BASE_NAME = Dict(
    "winter_wheat" => "wheatGDD",
    "winter_barley" => "barleyGDD",
    "winter_rape" => "rapeseedGDD",
    "silage_maize" => "maizeGDD",
    "spring_wheat" => "wheatGDD",
    "spring_barley" => "barleyGDD",
)

"European physiological baseline crop parameters replacing tropical/subtropical defaults."
function europeancropdefaults(crop_type; overrides = Dict{String,Any}())
    base = if crop_type == "winter_wheat"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5, "Theat" => 35,
            "AnaeroPoint" => 5, "pSenescence" => 0.70, "DryMatter" => 86,
            "CCx" => 0.95, "KcTop" => 1.10, "KcDecline" => 0.15,
            "RootMin" => 0.30, "RootMax" => 1.50,
            "PlantingDens" => 2_800_000, "SizeSeedling" => 1.0, "SizePlant" => 1.0,
            "WP" => 15.0, "WPy" => 100, "HI" => 40,
            "GDtranspLow" => 17.0,
        )
    elseif crop_type == "winter_barley"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5, "Theat" => 35,
            "AnaeroPoint" => 5, "pSenescence" => 0.70, "DryMatter" => 86,
            "CCx" => 0.92, "KcTop" => 1.10, "KcDecline" => 0.15,
            "RootMin" => 0.30, "RootMax" => 1.30,
            "PlantingDens" => 2_200_000, "SizeSeedling" => 1.0, "SizePlant" => 1.0,
            "WP" => 15.0, "WPy" => 100, "HI" => 40,
            "GDtranspLow" => 17.0,
        )
    elseif crop_type == "winter_rape"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 0.0, "Tupper" => 30.0, "Tcold" => 5, "Theat" => 35,
            "AnaeroPoint" => 5, "pSenescence" => 0.70, "DryMatter" => 91,
            "CCx" => 0.88, "KcTop" => 1.10, "KcDecline" => 0.08,
            "RootMin" => 0.30, "RootMax" => 1.50,
            "PlantingDens" => 400_000, "SizeSeedling" => 0.8, "SizePlant" => 0.8,
            "WP" => 15.0, "WPy" => 75, "HI" => 25, "aCoeff" => 10.0,
            "GDtranspLow" => 17.0,
        )
    elseif crop_type == "silage_maize"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 8.0, "Tupper" => 30.0, "Tcold" => 10, "Theat" => 40,
            "AnaeroPoint" => 5, "pSenescence" => 0.69, "DryMatter" => 35,
            "CCx" => 0.88, "KcTop" => 1.00, "KcDecline" => 0.20,
            "RootMin" => 0.30, "RootMax" => 1.60,
            "PlantingDens" => 100_000, "SizeSeedling" => 6.5, "SizePlant" => 6.5,
            "WP" => 31.0, "WPy" => 100, "HI" => 48,
            "GDtranspLow" => 15.0,
        )
    elseif crop_type == "spring_wheat"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5, "Theat" => 35,
            "AnaeroPoint" => 5, "pSenescence" => 0.70, "DryMatter" => 86,
            "CCx" => 0.92, "KcTop" => 1.10, "KcDecline" => 0.15,
            "RootMin" => 0.30, "RootMax" => 1.20,
            "PlantingDens" => 3_500_000, "SizeSeedling" => 1.0, "SizePlant" => 1.0,
            "WP" => 15.0, "WPy" => 100, "HI" => 40,
            "GDtranspLow" => 14.0,
        )
    elseif crop_type == "spring_barley"
        Dict{String,Any}(
            "ModeCycle" => :GDDays,
            "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5, "Theat" => 35,
            "AnaeroPoint" => 5, "pSenescence" => 0.65, "ECemin" => 8, "ECemax" => 28,
            "DryMatter" => 86,
            "CCx" => 0.90, "KcTop" => 1.10, "KcDecline" => 0.15,
            "RootMin" => 0.30, "RootMax" => 1.10,
            "PlantingDens" => 3_000_000, "SizeSeedling" => 1.0, "SizePlant" => 1.0,
            "WP" => 14.5, "WPy" => 100, "HI" => 42,
            "GDtranspLow" => 14.0,
        )
    else
        error("Unsupported crop_type: $crop_type")
    end
    for (k, v) in overrides
        base[k] = v
    end
    return base
end

"All arable soils of a region, mapping nosoil/nosoildata to loam as in Persefone."
function allregionalsoils(region)
    df = CSV.read(validation_data("region_soils.csv"), DataFrame)
    df = df[df.region .== region, :]
    shares = Dict{String,Float64}()
    for r in eachrow(df)
        s = r.soil in ("nosoil", "nosoildata") ? "loam" : String(r.soil)
        shares[s] = get(shares, s, 0.0) + Float64(r.share)
    end
    total = sum(values(shares))
    return sort!([(s, w / total) for (s, w) in shares]; by = x -> -x[2])
end

"Map each Persefone region to its set of nearby DWD phenology station IDs."
function regionalstations()
    df = CSV.read(validation_data("phenology", "regional_phenology.csv"), DataFrame;
                  select = [:region, :station_id])
    out = Dict{String,Set{Int}}()
    for r in eachrow(df)
        push!(get!(out, String(r.region), Set{Int}()), Int(r.station_id))
    end
    return out
end

"Parse semicolon-delimited DWD phenology records for stations in `station_set`."
function readdwdrecords(path, station_set, wanted_phases, winter_crop::Bool; existing = Dict{Tuple{Int,Int,Int},Date}())
    isfile(path) || return existing
    open(path, "r") do io
        hdr = strip.(split(readline(io), ';'))
        i_st = findfirst(==("Stations_id"), hdr)
        i_ph = findfirst(==("Phase_id"), hdr)
        i_dt = findfirst(==("Eintrittsdatum"), hdr)
        i_qb = findfirst(==("Eintrittsdatum_QB"), hdr)
        isnothing(i_st) && return existing
        for line in eachline(io)
            parts = split(line, ';')
            length(parts) < max(i_st, i_ph, i_dt, i_qb) && continue
            st = tryparse(Int, strip(parts[i_st]))
            (isnothing(st) || !(st in station_set)) && continue
            ph = tryparse(Int, strip(parts[i_ph]))
            (isnothing(ph) || !(ph in wanted_phases)) && continue
            qb = tryparse(Int, strip(parts[i_qb]))
            (isnothing(qb) || !(qb in 0:3)) && continue
            dts = strip(parts[i_dt])
            length(dts) == 8 || continue
            y = tryparse(Int, dts[1:4])
            m = tryparse(Int, dts[5:6])
            d = tryparse(Int, dts[7:8])
            (isnothing(y) || isnothing(m) || isnothing(d)) && continue
            dt = try Date(y, m, d) catch; continue end
            season = (winter_crop && ph in (10, 12, 14) && m >= 7) ? y + 1 : y
            key = (st, season, ph)
            haskey(existing, key) || (existing[key] = dt)
        end
    end
    return existing
end

"Per-season regional median dates across all stations in `region` for `years`."
function regionalphenologydates(region, crop_type, years; stations = regionalstations())
    st_set = stations[region]
    winter = crop_type != "silage_maize"
    wanted = if crop_type == "winter_wheat"
        Set([10, 12, 15, 18, 21, 24])
    elseif crop_type == "winter_barley"
        Set([10, 12, 15, 18, 21, 24])
    elseif crop_type == "winter_rape"
        Set([5, 7, 10, 12, 14, 22, 24, 67])
    elseif crop_type == "silage_maize"
        Set([5, 10, 12, 19, 24, 39, 65])
    else
        error("Unsupported crop_type: $crop_type")
    end
    recs = Dict{Tuple{Int,Int,Int},Date}()
    if haskey(DWD_CROP_FILES, crop_type)
        hist, akt = DWD_CROP_FILES[crop_type]
        readdwdrecords(validation_data("raw", "dwd-phenology", hist), st_set, wanted, winter; existing = recs)
        readdwdrecords(validation_data("raw", "dwd-phenology", akt), st_set, wanted, winter; existing = recs)
        if crop_type == "winter_rape"
            readdwdrecords(datadir("exp_raw", "phenology_winter_rape.csv"), st_set, Set([7]), winter; existing = recs)
        elseif crop_type == "silage_maize"
            readdwdrecords(datadir("exp_raw", "phenology_silage_maize.csv"), st_set, Set([39]), false; existing = recs)
        end
    end
    yr_set = Set(years)
    grouped = Dict{Tuple{Int,Int},Vector{Int}}()
    for ((_, season, ph), dt) in recs
        season in yr_set || continue
        push!(get!(grouped, (season, ph), Int[]), Dates.value(dt))
    end
    medians = Dict{Tuple{Int,Int},Date}()
    for (k, vals) in grouped
        isempty(vals) && continue
        medians[k] = Date(Dates.UTInstant(Day(round(Int, median(vals)))))
    end
    return medians
end

"Cumulative GDD table (AquaCrop method 3) from `sowdate` through `enddate`."
function cumgddseries(clim_df, sowdate::Date, enddate::Date, tbase::Float64, tupper::Float64)
    i1 = searchsortedfirst(clim_df.date, sowdate)
    i2 = searchsortedlast(clim_df.date, enddate)
    (i1 > nrow(clim_df) || i2 < i1 || clim_df.date[i1] != sowdate) && return Dict{Date,Float64}()
    out = Dict{Date,Float64}()
    acc = 0.0
    for i in i1:i2
        acc += AquaCrop.degrees_day(tbase, tupper, clim_df.min_temperature[i], clim_df.max_temperature[i], 3)
        out[clim_df.date[i]] = acc
    end
    return out
end

"Multi-station regional median GDD stages over `fit_years` strictly (no test-year leakage)."
function regionalphenologygdd(region, crop_type, clim_df, fit_years;
                              tbase::Float64, tupper::Float64, sowmode::Symbol = :dwd,
                              stations = regionalstations())
    med = regionalphenologydates(region, crop_type, fit_years; stations)
    germ_v, elong_v, flow_v, lenfl_v, ripe_v, harv_v = Float64[], Float64[], Float64[], Float64[], Float64[], Float64[]
    el_ph = crop_type == "winter_rape" ? 67 : (crop_type == "silage_maize" ? 65 : 15)
    fl_ph = crop_type in ("winter_wheat", "winter_barley") ? 18 : 5
    rp_ph = crop_type == "winter_rape" ? 22 : (crop_type == "silage_maize" ? 19 : 21)
    hv_ph = crop_type == "silage_maize" ? 39 : 24
    for yr in fit_years
        sow = sowmode == :farm ? farmsowdate(crop_type, yr) : get(med, (yr, 10), nothing)
        harv = get(med, (yr, hv_ph), nothing)
        (isnothing(sow) || isnothing(harv) || harv <= sow) && continue
        gdd = cumgddseries(clim_df, sow, harv, tbase, tupper)
        isempty(gdd) && continue
        haskey(gdd, harv) && push!(harv_v, gdd[harv])
        d_sow_obs = get(med, (yr, 10), nothing)
        d_em = get(med, (yr, 12), nothing)
        if !isnothing(d_sow_obs) && !isnothing(d_em) && d_sow_obs < d_em
            gdd_em = cumgddseries(clim_df, d_sow_obs, d_em, tbase, tupper)
            haskey(gdd_em, d_em) && push!(germ_v, gdd_em[d_em])
        end
        d_el = get(med, (yr, el_ph), nothing)
        !isnothing(d_el) && sow < d_el < harv && haskey(gdd, d_el) && push!(elong_v, gdd[d_el])
        d_fl = get(med, (yr, fl_ph), nothing)
        if !isnothing(d_fl) && sow < d_fl < harv && haskey(gdd, d_fl)
            push!(flow_v, gdd[d_fl] + ANTHESIS_OFFSET_GDD[crop_type])
            if crop_type == "winter_rape"
                d_ef = get(med, (yr, 7), nothing)
                if !isnothing(d_ef) && d_fl < d_ef < harv && haskey(gdd, d_ef)
                    push!(lenfl_v, gdd[d_ef] - gdd[d_fl])
                end
            end
        end
        d_rp = get(med, (yr, rp_ph), nothing)
        !isnothing(d_rp) && sow < d_rp < harv && haskey(gdd, d_rp) && push!(ripe_v, gdd[d_rp])
    end
    length(harv_v) >= 4 || error("Insufficient multi-station harvest records for $region $crop_type")
    germ = isempty(germ_v) ? 100 : round(Int, median(germ_v))
    harv = round(Int, median(harv_v))
    flow = isempty(flow_v) ? round(Int, 0.55 * harv) : round(Int, median(flow_v))
    elong = isempty(elong_v) ? round(Int, 0.78 * flow) : round(Int, median(elong_v))
    lenfl = length(lenfl_v) >= 4 ? round(Int, median(lenfl_v)) : DEFAULT_FLOWERING_GDD[crop_type]
    ripe = isempty(ripe_v) ? round(Int, 0.90 * harv) : round(Int, median(ripe_v))
    return (germ = germ, elong = elong, flow = flow, lenflow = lenfl, ripe = ripe, harv = harv,
            n_seasons = length(harv_v), med_dates = med)
end

"Derive exact AquaCrop GDDCDC matching `length_canopy_decline(ccx, cdc) == nd`."
function cdcfromdeclinegdd(ccx::Float64, nd::Int)
    return ((ccx + 2.29) / ((nd - 0.50) * 3.33)) * log(1.0 + 1.0 / 0.05)
end

"Build stage-consistent AquaCrop parameter dictionary satisfying all ordering and HIo invariants."
function buildstageparameters(base_dict::Dict{String,Any}, pheno, crop_type::String;
                              f_stay::Float64 = 0.45, delta_fc::Int = 120,
                              hio_frac::Float64 = 0.85, fc_anchor::Symbol = :booting)
    d = copy(base_dict)
    ccx = Float64(d["CCx"])
    cco = (Float64(d["PlantingDens"]) / 10000.0) * (Float64(d["SizeSeedling"]) / 10000.0)

    g_germ = clamp(pheno.germ, 40, 260)
    g_flow = max(g_germ + 320, pheno.flow)
    g_fc = if crop_type == "silage_maize"
        clamp(round(Int, 0.85 * g_flow), g_germ + 150, g_flow - 40)
    elseif fc_anchor == :booting
        boot_gap = crop_type == "winter_rape" ? 80 : delta_fc
        lo_fc = min(g_flow - 50, max(g_germ + 250, pheno.elong))
        clamp(g_flow - boot_gap, lo_fc, g_flow - 50)
    elseif fc_anchor == :elong
        clamp(pheno.elong + delta_fc, g_germ + 250, g_flow - 60)
    else
        error("Unsupported fc_anchor: $fc_anchor")
    end
    gddcgc = log((0.25 * ccx * ccx / cco) / (ccx - 0.98 * ccx)) / (g_fc - g_germ)

    g_lenfl = clamp(pheno.lenflow, 100, 450)
    g_endfl = g_flow + g_lenfl
    g_harv = max(g_endfl + 200, pheno.harv)
    avail_post = max(40, g_harv - g_endfl - 150)
    g_sen = g_endfl + round(Int, clamp(f_stay, 0.10, 0.85) * avail_post)
    g_sen = clamp(g_sen, g_endfl + 10, g_harv - 120)
    gddcdc = cdcfromdeclinegdd(ccx, g_harv - g_sen)
    g_hio = min(DEFAULT_HIO_GDD[crop_type], max(50, round(Int, hio_frac * (g_harv - g_flow))))
    g_maxroot = clamp(round(Int, 0.90 * g_flow), g_germ + 200, g_flow)

    d["GDDaysToGermination"] = g_germ
    d["GDDaysToFullCanopy"] = g_fc
    d["GDDCGC"] = gddcgc
    d["GDDaysToFlowering"] = g_flow
    d["GDDLengthFlowering"] = g_lenfl
    d["GDDaysToSenescence"] = g_sen
    d["GDDCDC"] = gddcdc
    d["GDDaysToHarvest"] = g_harv
    d["GDDaysToHIo"] = g_hio
    d["GDDaysToMaxRooting"] = g_maxroot

    g98_eff = AquaCrop.days_to_reach_cc_with_given_cgc(0.98 * ccx, cco, ccx, gddcgc, g_germ)
    @assert 0 < g_germ < g98_eff < g_flow < g_endfl <= g_sen < g_harv "Stage ordering violated: germ=$g_germ g98=$g98_eff flow=$g_flow endfl=$g_endfl sen=$g_sen harv=$g_harv"
    @assert 0 < g_hio <= g_harv - g_flow "GDDaysToHIo violated: hio=$g_hio avail=$(g_harv - g_flow)"
    return d
end

"Run one AquaCrop season identically to Persefone, returning harvest, stress, and daily diagnostics."
function runpersefoneseason(soil_type, crop_name, crop_dict, sowdate::Date, enddate::Date, clim_df;
                            diag_dates::Vector{Date} = Date[],
                            daily_hook = nothing,
                            return_daily::Bool = false,
                            use_full_sim_end::Bool = false)
    c1 = max(clim_df.date[1], sowdate - Year(1))
    plan_end = min(clim_df.date[end], sowdate + Year(2))
    sim_end = use_full_sim_end ? plan_end : min(plan_end, enddate + Day(30))
    i1 = searchsortedfirst(clim_df.date, c1)
    i2 = searchsortedlast(clim_df.date, plan_end)
    sub = @view clim_df[i1:i2, :]
    kwargs = (runtype = NoFileRun(),
              Simulation_DayNr1 = sowdate, Simulation_DayNrN = sim_end,
              Crop_Day1 = sowdate, Crop_DayN = plan_end,
              soil_type = soil_type, crop_type = crop_name,
              InitialClimDate = sub.date[1],
              Tmin = sub.min_temperature, Tmax = sub.max_temperature,
              ETo = sub.potential_evapotranspiration, Rain = sub.precipitation,
              soil_layers = Dict("Thickness" => SOIL_DEPTH),
              crop = crop_dict)
    cropfield, all_ok = start_cropfield(; kwargs...)
    all_ok.logi || return nothing
    crop = cropfield.gvars[:crop]
    if crop.DaysToHarvest <= 0 ||
       (crop.subkind in (:Grain, :Tuber) && !(crop.DaysToHIo > 0 && 0 < crop.dHIdt < Inf))
        return nothing
    end
    stop_date = min(enddate, sim_end)
    matured = false
    harv_date = stop_date
    for dt in sowdate:Day(1):stop_date
        AquaCrop.dailyupdate!(cropfield)
        !isnothing(daily_hook) && daily_hook(cropfield, dt)
        st = cropfield.dayout.Stage
        if !isempty(st) && last(st) == 0
            matured = true
            harv_date = dt + Day(1)
            break
        end
    end
    df = cropfield.dayout
    isempty(df) && return nothing
    dry_yield = Float64(df[end, "Y(dry)"].val)
    biomass = Float64(df[end, "Biomass"].val)
    hi = Float64(df[end, "HI"])
    flow_date = sowdate + Day(crop.DaysToFlowering)
    dates = df.Date
    diags = Dict{Date,Tuple{Float64,Float64}}()
    for d in diag_dates
        j = searchsortedfirst(dates, d)
        if j <= length(dates) && dates[j] == d
            diags[d] = (Float64(df[j, "CC"]), Float64(df[j, "Biomass"].val))
        end
    end
    stresstot = cropfield.gvars[:stresstot]
    tr_sum = sum(x -> Float64(x.val), df.Tr)
    trx_sum = sum(x -> Float64(x.val), df.Trx)
    daily = return_daily ? (dates = copy(dates), cc = Float64.(df.CC),
                            bio = [Float64(x.val) for x in df.Biomass]) : nothing
    return (dry_yield = dry_yield, biomass = biomass, matured = matured,
            harvest_date = harv_date, flowering_date = flow_date,
            hi = hi, g98_eff = crop.GDDaysToFullCanopy,
            temp_str = Float64(stresstot.Temp), exp_str = Float64(stresstot.Exp),
            sto_str = Float64(stresstot.Sto), tr_mm = tr_sum, trx_mm = trx_sum,
            peak_cc = maximum(df.CC), peak_bio = maximum(x -> Float64(x.val), df.Biomass),
            diags = diags, daily = daily)
end
