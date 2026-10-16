"""
    calibrate_biomass_yield_parameters!(crop_dict, crop_name, soil_type, hk_clim_df, var_name,  phenology_df, target_array; kw...)

changes a canopy-root-precalibrated crop_dict with the calibrated crop parameters related to biomass (or yield) process (depending of var_name==:Biomass or :Yield) 
"""
function calibrate_biomass_yield_parameters!(crop_dict, crop_name, soil_type, hk_clim_df, var_name,  phenology_df, target_array; kw...)
    @assert var_name in [:Biomass, :Yield] "var_name should be either :Biomass or :Yield"
    
    # setup the crop since we need some parameters of it
    crop = AquaCrop.RepCrop()
    AquaCrop.set_crop!(crop, crop_name; aux = nothing)

    i = find_closest_to_median(target_array)

    crop_date = phenology_df[i,:sowingdate]
    target_value = target_array[i]

    u, pars = _calibrate_biomass_yield_parameters(crop, crop_dict, crop_name, soil_type, crop_date, hk_clim_df, target_value, var_name; kw...)
    apply_solution!(crop_dict, u, pars, crop, var_name)
    return nothing
end

"""
    apply_solution!(crop_dict, u, pars, crop, var_name)

store the optimised parameters `u` in `crop_dict`, with the derived GDDaysToSenescence and an integer HI
"""
function apply_solution!(crop_dict, u, pars, crop, var_name)
    merge!(crop_dict, trial_crop_dict(u, pars, crop, crop_dict, var_name))
    return nothing
end

"""
    pars = biomass_yield_parameter_bounds(crop, crop_dict, var_name)

parameters calibrated in the biomass/yield step: name => [index, lower bound, upper bound, unused initial value]
"""
function biomass_yield_parameter_bounds(crop, crop_dict, var_name)
    # parameters to calibrate have some bounds and initial condition picked by hand
    pars = Dict(
        "GDtranspLow" => [1, 2, crop.Tupper-crop.Tbase-5, 2],
        "WP" => [2, 0.8*crop.WP, 1.33*crop.WP, 1.33*crop.WP],
        "GDDCGC" => [3, 0.8*crop_dict["GDDCGC"], 1.33*crop_dict["GDDCGC"], crop_dict["GDDCGC"]],
        "GDDCDC" => [4, 0.8*crop_dict["GDDCDC"], 1.33*crop_dict["GDDCDC"], crop_dict["GDDCDC"]*1.33],
    )
    if var_name == :Yield
        pars["HI"] = [5, 0.9*crop.HI, 1.1*crop.HI, crop.HI]
    end
    return pars
end

"""
    trial = trial_crop_dict(x, pars, crop, crop_dict, var_name)

crop parameters for the optimiser's trial vector `x`
"""
function trial_crop_dict(x, pars, crop, crop_dict, var_name)
    # given GDDCDC recalculate GDDaysToSenescence
    cdc = x[Int(pars["GDDCDC"][1])]
    ltosenscence = recalculate_GDDaysToSenescence(cdc, crop_dict["GDDaysToHarvest"], crop.CCx)
    _crop_dict = Dict(
                "GDDaysToSenescence" => round(Int,ltosenscence),
                "GDtranspLow" => x[Int(pars["GDtranspLow"][1])],
                "WP" => x[Int(pars["WP"][1])],
                "GDDCGC" => x[Int(pars["GDDCGC"][1])],
                "GDDCDC" => x[Int(pars["GDDCDC"][1])],
    )
    if var_name == :Yield
        _crop_dict["HI"] = round(Int,x[Int(pars["HI"][1])])
    end
    return merge(crop_dict, _crop_dict)
end

"""
    u = solve_bounded(get_val, pars; kw...)

minimise `get_val(x, pars)` within the bounds of `pars` with BlackBoxOptim
"""
function solve_bounded(get_val, pars; kw...)
    lb = zeros(length(pars))
    ub = zeros(length(pars))
    u0 = zeros(length(pars))
    for key in keys(pars)
        ii = Int(pars[key][1])
        lb[ii] = pars[key][2]
        ub[ii] = pars[key][3]
        u0[ii] = (ub[ii] + lb[ii])/2
    end
    prob = OptimizationProblem(get_val, u0, pars, lb = lb, ub = ub)
    maxiters = get(kw, :maxiters, 100)
    rng_seed = get(kw, :rng_seed, nothing)
    # BlackBoxOptim seeds only when the run starts, after drawing the initial population
    # (`Random` via BlackBoxOptim: not a direct dependency of this project)
    isnothing(rng_seed) || OptimizationBBO.BlackBoxOptim.Random.seed!(rng_seed)
    sol = solve(prob, BBO_adaptive_de_rand_1_bin_radiuslimited();
                maxiters=maxiters,
                (isnothing(rng_seed) ? (; ) : (; RngSeed=rng_seed, RandomizeRngSeed=false))...
    )
    return sol.u
end

function _calibrate_biomass_yield_parameters(crop, crop_dict, crop_name, soil_type, crop_date, hk_clim_df, target_value, var_name; kw...)
    pars = biomass_yield_parameter_bounds(crop, crop_dict, var_name)

    # optimization function; targets are dry matter (t/ha): grain dry yield or above-ground biomass
    function get_val(x, p)
        cropfield, all_ok = run_simulation(soil_type, crop_name, crop_date, hk_clim_df;
                                           crop_dict = trial_crop_dict(x, p, crop, crop_dict, var_name))
        if !all_ok.logi
            return Inf
        else
            if var_name == :Yield
                return (cropfield.dayout[end,"Y(dry)"].val - target_value)^2
            elseif var_name == :Biomass
                return (cropfield.dayout[end,"Biomass"].val - target_value)^2
            end
        end
    end

    return solve_bounded(get_val, pars; kw...), pars
end

function recalculate_GDDaysToSenescence(cdcval, ltoharvest, ccxval)
    return ltoharvest - ((ccxval+2.29)/((cdcval)*3.33))*log(1 + 1/0.05) 
end

function find_closest_to_median(target_array)
    mu = mean(target_array)
    m = median(target_array)

    if length(target_array)%2 != 0
        _, i = findmin(xx->abs(xx-m), target_array) 
    else
        if mu >= m
            ii = -1
        else
            ii = 1
        end
        _, i = findmin(xx->abs(xx-m*(1 + ii*0.001) ), target_array) 
    end

    return i 
end
