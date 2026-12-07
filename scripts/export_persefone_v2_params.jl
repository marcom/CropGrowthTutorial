#!/usr/bin/env julia
# Fit true P3a AquaCrop crop parameters across all 7 Persefone German regions on
# 2005-2016 using all regional arable soils:
#   - Regional multi-station DWD phenology (2005-2016 strictly)
#   - Germany-pooled (GDtranspLow, f_stay)
#   - Per-region WP_r within physiological bounds
# Also benchmarks single-national-WP (P3_nat) side-by-side on 2017-2024 OOS, and
# exports all 28 regional .toml files (winter_wheat, winter_barley, winter_rape,
# maize) into PERSEFONE_ROOT/data/crops/aquacrop/regions/<region>/.
#
# Usage:
#   PERSEFONE_ROOT=<persefone_dir> julia --project=. scripts/export_persefone_v2_params.jl [crop_type...]

using DrWatson
@quickactivate "CropGrowthTutorial"

using AquaCrop
using CropGrowthTutorial
using CSV
using DataFrames
using Dates
using LinearAlgebra
using Printf
using Statistics

const CGT = CropGrowthTutorial
const FIT_YEARS = collect(2005:2016)
const TEST_YEARS = collect(2017:2024)
const ALL_YEARS = collect(2005:2024)

const PERSEFONE_FILE = Dict(
    "winter_wheat" => "winter_wheat",
    "winter_barley" => "winter_barley",
    "winter_rape" => "winter_rape",
    "silage_maize" => "maize",
)

const H2_PARAMS = Dict(
    "winter_wheat" => (101.211, 4.675, 1.023),
    "winter_barley" => (99.827, 4.337, 1.809),
    "winter_rape" => (167.176, 3.983, 2.749),
    "silage_maize" => (304.874, 3.174, 1.109),
)

const CROP_SPECS = Dict(
    "winter_wheat" => (
        overrides = Dict{String,Any}("HI" => 40, "WPy" => 100, "CCx" => 0.95,
                                     "KcTop" => 1.10, "KcDecline" => 0.15,
                                     "SizeSeedling" => 1.0, "PlantingDens" => 2_800_000,
                                     "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5,
                                     "AnaeroPoint" => 5, "pSenescence" => 0.70),
        fc_anchor = :booting, hio_frac = 0.85,
        wp_bounds = (13.5, 17.5), wp0 = 15.0,
        gd_grid = collect(14.0:1.0:22.0),
        f_stay_grid = [0.25, 0.35, 0.45, 0.55],
    ),
    "winter_barley" => (
        overrides = Dict{String,Any}("HI" => 40, "WPy" => 100, "CCx" => 0.92,
                                     "KcTop" => 1.10, "KcDecline" => 0.15,
                                     "SizeSeedling" => 1.0, "PlantingDens" => 2_200_000,
                                     "Tbase" => 0.0, "Tupper" => 26.0, "Tcold" => 5,
                                     "AnaeroPoint" => 5, "pSenescence" => 0.70),
        fc_anchor = :booting, hio_frac = 0.85,
        wp_bounds = (13.5, 17.5), wp0 = 15.0,
        gd_grid = collect(14.0:1.0:22.0),
        f_stay_grid = [0.25, 0.35, 0.45, 0.55],
    ),
    "winter_rape" => (
        overrides = Dict{String,Any}("HI" => 25, "WPy" => 75, "CCx" => 0.88,
                                     "KcTop" => 1.10, "KcDecline" => 0.08,
                                     "SizeSeedling" => 0.8, "PlantingDens" => 400_000,
                                     "Tbase" => 0.0, "Tupper" => 30.0,
                                     "Tcold" => CropGrowthTutorial.WINTER_RAPE_TCOLD,
                                     "AnaeroPoint" => 5, "pSenescence" => 0.70,
                                     "aCoeff" => 10.0),
        fc_anchor = :booting, hio_frac = 0.85,
        wp_bounds = (13.5, 17.5), wp0 = 15.0,
        gd_grid = collect(14.0:1.0:22.0),
        f_stay_grid = [0.25, 0.35, 0.45, 0.55],
    ),
    "silage_maize" => (
        overrides = Dict{String,Any}("CCx" => 0.88, "KcTop" => 1.00, "KcDecline" => 0.20,
                                     "SizeSeedling" => 6.5, "PlantingDens" => 100_000,
                                     "Tbase" => 8.0, "Tupper" => 30.0, "Tcold" => 10,
                                     "Theat" => 40, "AnaeroPoint" => 5, "pSenescence" => 0.69),
        fc_anchor = :booting, hio_frac = 1.0,
        wp_bounds = (27.5, 34.5), wp0 = 31.0,
        gd_grid = collect(11.0:1.0:17.0),
        f_stay_grid = [0.25, 0.35, 0.45, 0.55],
    ),
)

function heightfrombio(bio::Float64, hmax::Float64, bhalf::Float64, shape::Float64)
    bio <= 0.0 && return 0.0
    z = (bio / bhalf)^shape
    isinf(z) && return hmax
    return hmax * z / (1.0 + z)
end

function safecor(x::Vector{Float64}, y::Vector{Float64})
    length(x) < 3 && return NaN
    (std(x) == 0 || std(y) == 0) && return NaN
    return cor(x, y)
end

function makecropdict(crop_type::String, base::Dict{String,Any}, pheno,
                      gd_low::Float64, f_stay::Float64, wp::Float64,
                      fc_anchor::Symbol, hio_frac::Float64)
    d = copy(base)
    d["GDtranspLow"] = gd_low
    d["WP"] = wp
    d = CGT.buildstageparameters(d, pheno, crop_type; f_stay, fc_anchor, hio_frac)
    if crop_type == "silage_maize"
        d["GDDaysToHIo"] = d["GDDaysToHarvest"] - d["GDDaysToFlowering"]
    end
    return d
end

"Simulate one region on its fit seasons at a given (gd_low, f_stay, wp)."
function evalregionfit(crop_type::String, rd, base::Dict{String,Any},
                       gd_low::Float64, f_stay::Float64, wp::Float64,
                       fc_anchor::Symbol, hio_frac::Float64)
    base_name = CGT.AQUACROP_BASE_NAME[crop_type]
    is_silage = crop_type == "silage_maize"
    d = makecropdict(crop_type, base, rd.pheno, gd_low, f_stay, wp, fc_anchor, hio_frac)
    obs_v = Float64[]
    sim_v = Float64[]
    n_unmat = 0
    for s in rd.fit_seasons
        y_w = 0.0
        ok_all = true
        for (soil, share) in rd.soils
            out = CGT.runpersefoneseason(soil, base_name, d, s.sowdate, s.enddate, rd.clim)
            if isnothing(out) || (!is_silage && !out.matured)
                ok_all = false
                break
            end
            y_w += share * (is_silage ? out.biomass : out.dry_yield)
        end
        push!(obs_v, s.observed)
        if ok_all
            push!(sim_v, y_w)
        else
            n_unmat += 1
            push!(sim_v, 0.0)
        end
    end
    mse = mean((sim_v .- obs_v) .^ 2)
    return (obs = obs_v, sim = sim_v, mse = mse, n_unmat = n_unmat)
end

"Analytical optimal WP under exact linearity (exact to machine precision for C3 WP <= 20)."
function linearwp(sim0::Vector{Float64}, obs::Vector{Float64}, wp0::Float64, wplo::Float64, wphi::Float64)
    den = dot(sim0, sim0)
    wp = den > 0 ? clamp(wp0 * dot(sim0, obs) / den, wplo, wphi) : wp0
    return round(wp; digits = 3)
end

"1D golden-section refinement of WP for one region (used for C4 maize 20 < WP < 40), checking endpoints."
function refineregionwp(crop_type::String, rd, base::Dict{String,Any},
                        gd_low::Float64, f_stay::Float64, wp_lin::Float64,
                        wplo::Float64, wphi::Float64, fc_anchor::Symbol, hio_frac::Float64)
    phi = (sqrt(5.0) - 1.0) / 2.0
    a = max(wplo, wp_lin - 1.0)
    b = min(wphi, wp_lin + 1.0)
    best_wp = wp_lin
    best_res = evalregionfit(crop_type, rd, base, gd_low, f_stay, wp_lin, fc_anchor, hio_frac)
    for ep in unique([a, b])
        ep == wp_lin && continue
        r = evalregionfit(crop_type, rd, base, gd_low, f_stay, ep, fc_anchor, hio_frac)
        if r.mse < best_res.mse
            best_wp, best_res = ep, r
        end
    end
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc = evalregionfit(crop_type, rd, base, gd_low, f_stay, c, fc_anchor, hio_frac)
    fd = evalregionfit(crop_type, rd, base, gd_low, f_stay, d, fc_anchor, hio_frac)
    fc.mse < best_res.mse && (best_wp, best_res = c, fc)
    fd.mse < best_res.mse && (best_wp, best_res = d, fd)
    for _ in 1:8
        if fc.mse < fd.mse
            b = d; d = c; fd = fc
            c = b - phi * (b - a)
            fc = evalregionfit(crop_type, rd, base, gd_low, f_stay, c, fc_anchor, hio_frac)
            fc.mse < best_res.mse && (best_wp, best_res = c, fc)
        else
            a = c; c = d; fc = fd
            d = a + phi * (b - a)
            fd = evalregionfit(crop_type, rd, base, gd_low, f_stay, d, fc_anchor, hio_frac)
            fd.mse < best_res.mse && (best_wp, best_res = d, fd)
        end
    end
    wp_final = round(best_wp; digits = 3)
    res_final = evalregionfit(crop_type, rd, base, gd_low, f_stay, wp_final, fc_anchor, hio_frac)
    return (wp = wp_final, res = res_final)
end

"Detailed 7-region evaluation across `years` using Persefone's exact Skylark rules and soil-weighted height."
function evaldetailedregions(crop_type::String, rdata, base::Dict{String,Any},
                             gd_low::Float64, f_stay::Float64, wp_by_region::Dict{String,Float64},
                             fc_anchor::Symbol, hio_frac::Float64, years::Vector{Int})
    base_name = CGT.AQUACROP_BASE_NAME[crop_type]
    is_silage = crop_type == "silage_maize"
    hmax, bhalf, hshape = H2_PARAMS[crop_type]

    all_obs = Float64[]; all_sim = Float64[]; all_hderr = Float64[]; all_peak = Float64[]
    feb_cc = Float64[]; feb_bio = Float64[]; feb_h = Float64[]
    apr_cc = Float64[]; apr_bio = Float64[]; apr_h = Float64[]
    forage_q_v = Float64[]; forage_ok_v = Float64[]; nest_v = Float64[]
    n_tot = 0; n_mat = 0; n_on_time = 0
    per_region = NamedTuple[]

    for rd in rdata
        wp = wp_by_region[rd.region]
        d = makecropdict(crop_type, base, rd.pheno, gd_low, f_stay, wp, fc_anchor, hio_frac)
        r_obs = Float64[]; r_sim = Float64[]; r_hd = Float64[]; r_peak = Float64[]
        r_mat = 0; r_tot = 0
        seasons = CGT.regional_seasons(rd.region, crop_type, years)
        for s in seasons
            r_tot += 1; n_tot += 1
            maxh = CGT.maxharvestdate(crop_type, s.season)
            ddates = [Date(s.season, 2, 15), Date(s.season, 4, 15)]
            y_w = 0.0; pb_w = 0.0; hd_w = 0.0
            fc_w = 0.0; fb_w = 0.0; fh_w = 0.0
            ac_w = 0.0; ab_w = 0.0; ah_w = 0.0
            fq_w = 0.0; fok_w = 0.0; nok_w = 0.0
            ok_all = true; mat_all = true; ontime_all = true
            for (soil, share) in rd.soils
                out = CGT.runpersefoneseason(soil, base_name, d, s.sowdate, s.enddate, rd.clim;
                                             diag_dates = ddates, return_daily = true)
                if isnothing(out)
                    ok_all = false; mat_all = false; ontime_all = false
                    break
                end
                mat_all &= out.matured
                ontime_all &= (out.matured && out.harvest_date <= maxh)
                if !is_silage && !out.matured
                    ok_all = false
                    break
                end
                y_w += share * (is_silage ? out.biomass : out.dry_yield)
                pb_w += share * out.peak_bio
                hd_w += share * dayofyear(out.harvest_date)
                if haskey(out.diags, Date(s.season, 2, 15))
                    c, b = out.diags[Date(s.season, 2, 15)]
                    fc_w += share * c
                    fb_w += share * b
                    fh_w += share * heightfrombio(b, hmax, bhalf, hshape)
                end
                if haskey(out.diags, Date(s.season, 4, 15))
                    c, b = out.diags[Date(s.season, 4, 15)]
                    ac_w += share * c
                    ab_w += share * b
                    ah_w += share * heightfrombio(b, hmax, bhalf, hshape)
                end
                dmap = Dict{Date,Tuple{Float64,Float64}}()
                dl = out.daily
                for i in eachindex(dl.dates)
                    dmap[dl.dates[i]] = (dl.cc[i], dl.bio[i])
                end
                # Exact Persefone birds.jl foragequalityskylark (0..1) and allowsnestingskylark
                if !is_silage
                    fdays = Date(s.season, 2, 15):Day(1):Date(s.season, 3, 31)
                    fq_sum = 0.0; fhit = 0
                    for dt in fdays
                        c, b = get(dmap, dt, (0.0, 0.0))
                        h = heightfrombio(b, hmax, bhalf, hshape)
                        q = clamp(clamp(-c / 70.0 + 1.0, 0.0, 1.0) + clamp(-h / 50.0 + 1.0, 0.0, 1.0), 0.0, 1.0)
                        fq_sum += q
                        q > 0 && (fhit += 1)
                    end
                    fq_w += share * (fq_sum / length(fdays))
                    fok_w += share * (100.0 * fhit / length(fdays))
                end
                ndays = Date(s.season, 4, 15):Day(1):Date(s.season, 6, 30)
                nhit = count(dt -> begin
                    c, b = get(dmap, dt, (0.0, 0.0))
                    h = heightfrombio(b, hmax, bhalf, hshape)
                    15.0 <= h <= 45.0 && 20.0 <= c <= 100.0
                end, ndays)
                nok_w += share * (100.0 * nhit / length(ndays))
            end
            mat_all && (r_mat += 1; n_mat += 1)
            ontime_all && (n_on_time += 1)
            ok_all || continue
            push!(r_obs, s.observed); push!(r_sim, y_w); push!(r_peak, pb_w)
            push!(all_obs, s.observed); push!(all_sim, y_w); push!(all_peak, pb_w)
            if !is_silage
                push!(feb_cc, fc_w); push!(feb_bio, fb_w); push!(feb_h, fh_w)
                push!(apr_cc, ac_w); push!(apr_bio, ab_w); push!(apr_h, ah_w)
                push!(forage_q_v, fq_w); push!(forage_ok_v, fok_w)
            end
            push!(nest_v, nok_w)
            # Harvest observation: Phase 39 for silage maize (fallback Phase 24 in 2023-2024), Phase 24 for grains
            obs_hd = is_silage ? get(rd.all_med, (s.season, 39), get(rd.all_med, (s.season, 24), nothing)) :
                                 get(rd.all_med, (s.season, 24), nothing)
            if !isnothing(obs_hd)
                err = hd_w - dayofyear(obs_hd)
                push!(r_hd, err); push!(all_hderr, err)
            end
        end
        r_rmse = isempty(r_obs) ? NaN : sqrt(mean((r_sim .- r_obs) .^ 2))
        r_bias = isempty(r_obs) ? NaN : mean(r_sim .- r_obs)
        push!(per_region, (region = rd.region, wp = wp, n = length(r_obs), n_tot = r_tot, n_mat = r_mat,
                           rmse = r_rmse, bias = r_bias, r = safecor(r_sim, r_obs),
                           hd_bias = isempty(r_hd) ? NaN : mean(r_hd),
                           peak_bio = isempty(r_peak) ? NaN : mean(r_peak)))
    end
    reg_rs = [pr.r for pr in per_region if !isnan(pr.r)]
    reg_rmses = [pr.rmse for pr in per_region if !isnan(pr.rmse)]
    return (
        rmse = isempty(all_obs) ? NaN : sqrt(mean((all_sim .- all_obs) .^ 2)),
        mean_reg_rmse = isempty(reg_rmses) ? NaN : mean(reg_rmses),
        bias = isempty(all_obs) ? NaN : mean(all_sim .- all_obs),
        mean_reg_r = isempty(reg_rs) ? NaN : mean(reg_rs),
        pooled_r = safecor(all_sim, all_obs),
        n_ok = length(all_obs), n_tot = n_tot, n_mat = n_mat, n_on_time = n_on_time,
        hd_bias = isempty(all_hderr) ? NaN : mean(all_hderr),
        hd_mae = isempty(all_hderr) ? NaN : mean(abs.(all_hderr)),
        n_hd = length(all_hderr),
        peak_bio = isempty(all_peak) ? NaN : mean(all_peak),
        feb_cc = isempty(feb_cc) ? NaN : mean(feb_cc),
        feb_bio = isempty(feb_bio) ? NaN : mean(feb_bio),
        feb_h = isempty(feb_h) ? NaN : mean(feb_h),
        apr_cc = isempty(apr_cc) ? NaN : mean(apr_cc),
        apr_bio = isempty(apr_bio) ? NaN : mean(apr_bio),
        apr_h = isempty(apr_h) ? NaN : mean(apr_h),
        forage_q = isempty(forage_q_v) ? NaN : mean(forage_q_v),
        forage_ok = isempty(forage_ok_v) ? NaN : mean(forage_ok_v),
        nest_ok = isempty(nest_v) ? NaN : mean(nest_v),
        per_region = per_region,
    )
end

function runcrop(crop_type::String)
    spec = CROP_SPECS[crop_type]
    base = CGT.europeancropdefaults(crop_type; overrides = spec.overrides)
    base_name = CGT.AQUACROP_BASE_NAME[crop_type]
    is_c3 = spec.wp_bounds[2] <= 20.0
    stations = CGT.regionalstations()
    out_regions_dir = joinpath(CGT.persefone_root(), "data", "crops", "aquacrop", "regions")
    summary_dir = projectdir("tmp", "export_v2")
    mkpath(summary_dir)

    CGT.progress("=== Loading 7-region data for ", crop_type, " (base=", base_name, ") ===")
    rdata = NamedTuple[]
    for region in CGT.ALL_REGIONS
        clim = CGT.get_regional_climate(region)
        soils = CGT.allregionalsoils(region)
        pheno = CGT.regionalphenologygdd(region, crop_type, clim, FIT_YEARS;
                                         tbase = Float64(base["Tbase"]),
                                         tupper = Float64(base["Tupper"]),
                                         sowmode = :dwd, stations)
        all_med = CGT.regionalphenologydates(region, crop_type, ALL_YEARS; stations)
        fit_seasons = CGT.regional_seasons(region, crop_type, FIT_YEARS)
        push!(rdata, (; region, clim, soils, pheno, all_med, fit_seasons))
        CGT.progress("  ", region, ": n_soils=", length(soils), " n_fit=", length(fit_seasons),
                     " germ=", pheno.germ, " elong=", pheno.elong, " flow=", pheno.flow,
                     " lenfl=", pheno.lenflow, " harv=", pheno.harv)
    end

    CGT.progress("=== Single-pass P3a + P3_nat grid search (GDtranspLow x f_stay) on 2005-2016 all soils ===")
    wplo, wphi = spec.wp_bounds
    p3a_cands = NamedTuple[]
    p3nat_cands = NamedTuple[]
    for gd in spec.gd_grid, f_stay in spec.f_stay_grid
        all_obs = Float64[]; all_sim0 = Float64[]
        p3a_sq = Float64[]
        wp_map = Dict{String,Float64}()
        n_unmat_tot = 0
        for rd in rdata
            r0 = evalregionfit(crop_type, rd, base, gd, f_stay, spec.wp0, spec.fc_anchor, spec.hio_frac)
            n_unmat_tot += r0.n_unmat
            wp_r = linearwp(r0.sim, r0.obs, spec.wp0, wplo, wphi)
            wp_map[rd.region] = wp_r
            scale = wp_r / spec.wp0
            for (sv, ov) in zip(r0.sim, r0.obs)
                push!(p3a_sq, (sv * scale - ov)^2)
                push!(all_sim0, sv)
                push!(all_obs, ov)
            end
        end
        p3a_mse = mean(p3a_sq)
        wp_nat = linearwp(all_sim0, all_obs, spec.wp0, wplo, wphi)
        p3nat_mse = mean(((all_sim0 .* (wp_nat / spec.wp0)) .- all_obs) .^ 2)
        push!(p3a_cands, (gd = gd, f_stay = f_stay, wp_map = wp_map, mse = p3a_mse,
                          rmse = sqrt(p3a_mse), n_unmat = n_unmat_tot))
        push!(p3nat_cands, (gd = gd, f_stay = f_stay, wp = wp_nat, mse = p3nat_mse,
                            rmse = sqrt(p3nat_mse), n_unmat = n_unmat_tot))
    end
    sort!(p3a_cands; by = x -> x.mse)
    sort!(p3nat_cands; by = x -> x.mse)
    CGT.progress("Top 5 P3a (per-region WP) grid candidates for ", crop_type, ":")
    for c in p3a_cands[1:min(5, length(p3a_cands))]
        wps = join([@sprintf("%s=%.2f", r[1:3], c.wp_map[r]) for r in CGT.ALL_REGIONS], " ")
        @printf("  GDt=%.1f f_stay=%.2f fit_RMSE=%.4f unmat=%d [%s]\n",
                c.gd, c.f_stay, c.rmse, c.n_unmat, wps)
    end
    flush(stdout)

    # Exact verification (C3) or 1D golden-section refinement (C4 maize where 20 < WP < 40)
    win = if is_c3
        c = first(p3a_cands)
        # Verify exact AquaCrop WP linearity on winning P3a parameters
        max_lin_diff = 0.0
        exact_sq = Float64[]
        n_unmat_exact = 0
        for rd in rdata
            r0 = evalregionfit(crop_type, rd, base, c.gd, c.f_stay, spec.wp0, spec.fc_anchor, spec.hio_frac)
            wp_r = c.wp_map[rd.region]
            re = evalregionfit(crop_type, rd, base, c.gd, c.f_stay, wp_r, spec.fc_anchor, spec.hio_frac)
            n_unmat_exact += re.n_unmat
            pred = r0.sim .* (wp_r / spec.wp0)
            max_lin_diff = max(max_lin_diff, maximum(abs.(re.sim .- pred)))
            append!(exact_sq, (re.sim .- re.obs) .^ 2)
        end
        CGT.progress("C3 WP linearity verification: max_abs_diff = ", @sprintf("%.2e", max_lin_diff),
                     " exact_fit_RMSE = ", round(sqrt(mean(exact_sq)); digits = 4))
        @assert max_lin_diff < 1e-6 "C3 WP linearity violated: max_lin_diff=$max_lin_diff"
        (gd = c.gd, f_stay = c.f_stay, wp_map = c.wp_map, rmse = sqrt(mean(exact_sq)), n_unmat = n_unmat_exact)
    else
        CGT.progress("=== Refining per-region WP (C4 CO2 curve) on top 2 P3a candidates ===")
        refined = NamedTuple[]
        for c in p3a_cands[1:min(2, length(p3a_cands))]
            wp_ref = Dict{String,Float64}()
            exact_sq = Float64[]
            n_unmat_ref = 0
            for rd in rdata
                rf = refineregionwp(crop_type, rd, base, c.gd, c.f_stay, c.wp_map[rd.region],
                                    wplo, wphi, spec.fc_anchor, spec.hio_frac)
                wp_ref[rd.region] = rf.wp
                n_unmat_ref += rf.res.n_unmat
                append!(exact_sq, (rf.res.sim .- rf.res.obs) .^ 2)
            end
            push!(refined, (gd = c.gd, f_stay = c.f_stay, wp_map = wp_ref,
                            mse = mean(exact_sq), rmse = sqrt(mean(exact_sq)), n_unmat = n_unmat_ref))
            @printf("  Refined GDt=%.1f f_stay=%.2f -> exact_fit_RMSE=%.4f unmat=%d\n",
                    c.gd, c.f_stay, sqrt(mean(exact_sq)), n_unmat_ref)
        end
        sort!(refined; by = x -> x.mse)
        first(refined)
    end

    # Also evaluate best single-national-WP (P3_nat) for quantitative side-by-side comparison
    nat_top = first(p3nat_cands)
    nat_wp_map = Dict(r => nat_top.wp for r in CGT.ALL_REGIONS)

    CGT.progress("P3a WINNER for ", crop_type, ": GDtranspLow=", win.gd,
                 " f_stay=", win.f_stay, " fit_RMSE=", round(win.rmse; digits = 4),
                 " unmat=", win.n_unmat)

    fit_p3a = evaldetailedregions(crop_type, rdata, base, win.gd, win.f_stay, win.wp_map,
                                  spec.fc_anchor, spec.hio_frac, FIT_YEARS)
    test_p3a = evaldetailedregions(crop_type, rdata, base, win.gd, win.f_stay, win.wp_map,
                                   spec.fc_anchor, spec.hio_frac, TEST_YEARS)
    test_p3nat = evaldetailedregions(crop_type, rdata, base, nat_top.gd, nat_top.f_stay, nat_wp_map,
                                     spec.fc_anchor, spec.hio_frac, TEST_YEARS)

    # Export all 7 regional TOML files (P3a) via AquaCrop.set_crop! + AquaCrop.save_crop
    commit = readchomp(`git -C $(projectdir()) rev-parse --short HEAD`)
    pfile = PERSEFONE_FILE[crop_type]
    for rd in rdata
        wp_r = win.wp_map[rd.region]
        d = makecropdict(crop_type, base, rd.pheno, win.gd, win.f_stay, wp_r,
                         spec.fc_anchor, spec.hio_frac)
        crop = AquaCrop.RepCrop()
        AquaCrop.set_crop!(crop, base_name; aux = d)
        crop.SizePlant = Float64(base["SizePlant"])
        crop.CCini = crop.CCo
        crop.DryMatter = Int(base["DryMatter"])
        g98 = AquaCrop.days_to_reach_cc_with_given_cgc(0.98 * crop.CCx, crop.CCo, crop.CCx,
                                                       crop.GDDCGC, crop.GDDaysToGermination)
        @assert 0 < crop.GDDaysToGermination < g98 < crop.GDDaysToFlowering
        @assert crop.GDDaysToFlowering + crop.GDDLengthFlowering <= crop.GDDaysToSenescence < crop.GDDaysToHarvest
        @assert 0 < crop.GDDaysToHIo <= crop.GDDaysToHarvest - crop.GDDaysToFlowering

        outpath = joinpath(out_regions_dir, rd.region, pfile * ".toml")
        mkpath(dirname(outpath))
        soils_str = join(["$s:$(round(w; digits = 3))" for (s, w) in rd.soils], ",")
        head = "Calibrated AquaCrop parameters: crop_type=$crop_type base=$base_name " *
               "region=$(rd.region) soils=$soils_str fit_years=2005-2016 " *
               "WP=$wp_r GDtranspLow=$(win.gd) f_stay=$(win.f_stay) " *
               "(CropGrowthTutorial $commit)"
        AquaCrop.save_crop(outpath, crop, head)
        CGT.progress("Wrote ", outpath)
    end

    # Write markdown summary report
    mdpath = joinpath(summary_dir, crop_type * "_export_summary.md")
    open(mdpath, "w") do io
        println(io, "# Production P3a Calibration Summary: `$crop_type` (`$base_name` -> `$(pfile).toml`)")
        println(io)
        println(io, "- Pooled thermal/canopy parameters (`2005-2016`, all regional arable soils):")
        println(io, "  - `GDtranspLow = $(win.gd)` °C·d, `f_stay = $(win.f_stay)`")
        println(io, "  - Per-region `WP` (g/m²): " * join(["$(r)=$(win.wp_map[r])" for r in CGT.ALL_REGIONS], ", "))
        println(io, "  - Baseline: `HI=$(base["HI"])`, `WPy=$(base["WPy"])`, `CCx=$(base["CCx"])`, `KcTop=$(base["KcTop"])`, `KcDecline=$(base["KcDecline"])`, `SizeSeedling=$(base["SizeSeedling"])`, `PlantingDens=$(base["PlantingDens"])`, `RootMin=$(base["RootMin"])`, `RootMax=$(base["RootMax"])`, `Tbase=$(base["Tbase"])`, `Tupper=$(base["Tupper"])`, `Tcold=$(base["Tcold"])`, `Theat=$(base["Theat"])`, `AnaeroPoint=$(base["AnaeroPoint"])`, `pSenescence=$(base["pSenescence"])`" * (haskey(base, "aCoeff") ? ", `aCoeff=$(base["aCoeff"])`" : ""))
        println(io)
        println(io, "## Fit (`2005-2016`) vs Out-of-Sample (`2017-2024`): P3a (per-region WP) vs P3_nat (single national WP=$(nat_top.wp))")
        println(io)
        println(io, "| Model / Split | n_ok/n_tot | Mature | OnTime | Pooled RMSE | Mean Reg RMSE | Bias | Mean Reg r | Harv DOY bias (n) | Peak AGB | Feb15 CC/AGB/H2 | Apr15 CC/AGB/H2 | ForageQ / >0% | NestOK Apr15-Jun30 |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---|---|---|")
        for (lbl, ev) in (("P3a Fit 2005-2016", fit_p3a),
                          ("P3a OOS 2017-2024", test_p3a),
                          ("P3_nat OOS 2017-2024 (GDt=$(nat_top.gd),f=$(nat_top.f_stay),WP=$(nat_top.wp))", test_p3nat))
            @printf(io, "| %s | %d/%d | %d/%d | %d/%d | %.3f | %.3f | %+.3f | %.3f | %+.1fd (%d) | %.2f | %.1f%%/%.2f/%.1fcm | %.1f%%/%.2f/%.1fcm | %.3f / %.1f%% | %.1f%% |\n",
                    lbl, ev.n_ok, ev.n_tot, ev.n_mat, ev.n_tot, ev.n_on_time, ev.n_tot,
                    ev.rmse, ev.mean_reg_rmse, ev.bias, ev.mean_reg_r, ev.hd_bias, ev.n_hd,
                    ev.peak_bio, ev.feb_cc, ev.feb_bio, ev.feb_h, ev.apr_cc, ev.apr_bio, ev.apr_h,
                    ev.forage_q, ev.forage_ok, ev.nest_ok)
        end
        println(io)
        println(io, "## Per-Region Breakdown (`P3a OOS 2017-2024`)")
        println(io)
        println(io, "| Region | WP | Germ | FC | Flow | EndFl | Sen | Harv | HIo | n_ok/tot | OOS RMSE | OOS Bias | OOS r | Harv DOY bias | Peak AGB |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for (rd, pr) in zip(rdata, test_p3a.per_region)
            d = makecropdict(crop_type, base, rd.pheno, win.gd, win.f_stay, pr.wp,
                             spec.fc_anchor, spec.hio_frac)
            @printf(io, "| %s | %.3f | %d | %d | %d | %d | %d | %d | %d | %d/%d | %.3f | %+.3f | %.3f | %+.1f | %.2f |\n",
                    rd.region, pr.wp, d["GDDaysToGermination"], d["GDDaysToFullCanopy"],
                    d["GDDaysToFlowering"], d["GDDaysToFlowering"] + d["GDDLengthFlowering"],
                    d["GDDaysToSenescence"], d["GDDaysToHarvest"], d["GDDaysToHIo"],
                    pr.n, pr.n_tot, pr.rmse, pr.bias, pr.r, pr.hd_bias, pr.peak_bio)
        end

        if crop_type == "winter_rape"
            println(io)
            println(io, "## WinterRape `GDtranspLow` Tradeoff Table (`P3a`, `f_stay = $(win.f_stay)`, optimal per-region `WP`)")
            println(io)
            println(io, "| GDtranspLow | Mean WP | Fit RMSE | OOS RMSE | OOS Bias | Feb15 CC (%) | Feb15 AGB (t/ha) | Feb15 H2 (cm) | Apr15 CC (%) | Apr15 H2 (cm) | ForageQ / >0% | NestOK Apr15-Jun30 |")
            println(io, "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|")
            for gd_t in (16.0, 18.0, 20.0, 22.0)
                wp_t = Dict{String,Float64}()
                sq_t = Float64[]
                for rd in rdata
                    r0 = evalregionfit(crop_type, rd, base, gd_t, win.f_stay, spec.wp0, spec.fc_anchor, spec.hio_frac)
                    w = linearwp(r0.sim, r0.obs, spec.wp0, wplo, wphi)
                    wp_t[rd.region] = w
                    append!(sq_t, ((r0.sim .* (w / spec.wp0)) .- r0.obs) .^ 2)
                end
                ev_t = evaldetailedregions(crop_type, rdata, base, gd_t, win.f_stay, wp_t,
                                           spec.fc_anchor, spec.hio_frac, TEST_YEARS)
                @printf(io, "| %.1f | %.2f | %.3f | %.3f | %+.3f | %.1f | %.2f | %.1f | %.1f | %.1f | %.3f / %.1f%% | %.1f%% |\n",
                        gd_t, mean(values(wp_t)), sqrt(mean(sq_t)), ev_t.rmse, ev_t.bias,
                        ev_t.feb_cc, ev_t.feb_bio, ev_t.feb_h, ev_t.apr_cc, ev_t.apr_h,
                        ev_t.forage_q, ev_t.forage_ok, ev_t.nest_ok)
            end
        end
    end
    CGT.progress("Saved summary report: ", mdpath)
end

"Export European/German baseline Germany-wide TOMLs for spring_wheat and spring_barley."
function exportspringbaselines(out_regions_dir::AbstractString)
    commit = readchomp(`git -C $(projectdir()) rev-parse --short HEAD`)
    specs = [
        ("spring_wheat", "wheatGDD", 130, 1000, 1120, 160, 1496, 2000, 748),
        ("spring_barley", "barleyGDD", 120, 870, 980, 140, 1324, 1800, 697),
    ]
    for (crop_type, base_name, germ, fc, flow, lenfl, sen, harv, hio) in specs
        base = CGT.europeancropdefaults(crop_type)
        ccx = Float64(base["CCx"])
        cco = (Float64(base["PlantingDens"]) / 10_000.0) * (Float64(base["SizeSeedling"]) / 10_000.0)
        d = copy(base)
        d["GDDaysToGermination"] = germ
        d["GDDaysToFullCanopy"] = fc
        d["GDDaysToMaxRooting"] = round(Int, 0.90 * flow)
        d["GDDaysToFlowering"] = flow
        d["GDDLengthFlowering"] = lenfl
        d["GDDaysToSenescence"] = sen
        d["GDDaysToHarvest"] = harv
        d["GDDaysToHIo"] = hio
        d["GDDCGC"] = log((0.25 * ccx * ccx / cco) / (ccx - 0.98 * ccx)) / (fc - germ)
        d["GDDCDC"] = CGT.cdcfromdeclinegdd(ccx, harv - sen)

        crop = AquaCrop.RepCrop()
        AquaCrop.set_crop!(crop, base_name; aux = d)
        crop.SizePlant = Float64(base["SizePlant"])
        crop.CCini = crop.CCo
        crop.DryMatter = Int(base["DryMatter"])

        g98 = AquaCrop.days_to_reach_cc_with_given_cgc(0.98 * crop.CCx, crop.CCo, crop.CCx,
                                                       crop.GDDCGC, crop.GDDaysToGermination)
        @assert 0 < germ < g98 < flow < flow + lenfl <= sen < harv
        @assert 0 < hio <= harv - flow

        outpath = joinpath(out_regions_dir, "germany", crop_type * ".toml")
        mkpath(dirname(outpath))
        head = "European/German baseline AquaCrop parameters for $crop_type (March-sown, CropGrowthTutorial $commit)"
        AquaCrop.save_crop(outpath, crop, head)
        CGT.progress("Wrote ", outpath)
    end
end

function main(args = ARGS)
    crops = isempty(args) ? ["winter_wheat", "winter_barley", "winter_rape", "silage_maize", "spring_baselines"] : args
    out_regions_dir = joinpath(CGT.PERSEFONE_DIR, "data", "crops", "aquacrop", "regions")
    for c in crops
        if c == "spring_baselines"
            exportspringbaselines(out_regions_dir)
        else
            runcrop(c)
        end
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
