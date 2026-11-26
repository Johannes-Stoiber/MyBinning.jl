module MyBinning

using PythonPlot
using ProgressMeter

function write_1Dbinning(filename::String, binning::Matrix, limits::Tuple)
    Nbin = size(binning, 1)
    open(filename, "w") do f
        write(f, Nbin)
        write(f, collect(limits))
        write(f, binning)
    end 
end

function read_1Dbinning(filename::String)
    open(filename, "r") do f 
        Nbin = read(f, Int64)
        limits = Vector{Float64}(undef, 2)
        read!(f, limits)
        binning = Vector{Float64}(undef, Nbin)
        read!(f, binning)
        return binning, limits
    end 
end 

function write_2Dbinning(filename::String, binning::Matrix, xlim::Tuple, ylim::Tuple)
    Nbinx, Nbiny = size(binning)
    open(filename, "w") do f
        write(f, Nbinx)
        write(f, Nbiny)
        write(f, collect(xlim)) 
        write(f, collect(ylim))
        write(f, binning)
    end
end

function read_2Dbinning(filename::String)
    open(filename, "r") do f
        Nbinx = read(f, Int64)
        Nbiny = read(f, Int64)
        xlim = Vector{Float64}(undef, 2)
        ylim = Vector{Float64}(undef, 2)
        read!(f, xlim)
        read!(f, ylim)
        binning = Matrix{Float64}(undef, Nbinx, Nbiny)
        read!(f, binning)
        return binning, xlim, ylim
    end 
end 


function bin_1D(field::Vector{<:Real}, boundaries::Vector{<:Real}; weights::Union{Vector{<:Real},Nothing} = nothing, calc_mean::Bool = false, show_progress::Bool = false, additional_stats::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(boundaries), field) #Ref() tells broadcasting. that this is the vector to be treated as a scalar
    Nbin = size(boundaries, 1) - 1
    Nfield = size(field,1)
    counts = zeros(Int64,Nbin)
    if !isnothing(weights)
        weights_binned = zeros(eltype(weights[1]),Nbin)
    end 
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    
    for i = 1:Nfield
        if (0 < idx[i] <= Nbin)
            counts[idx[i]] += 1
            if !isnothing(weights)
                weights_binned[idx[i]] += weights[i] 
            end 
        end 
        if show_progress
            idx_p += 1
            ProgressMeter.update!(P, idx_p)
        end 
    end
    if isnothing(weights)
        if !additional_stats
            return counts
        else
            add_stats = Dict("count0" => sum(idx .== 0), "countN" => sum(idx.>Nbin))
            return counts, add_stats
        end 
        if !isnothing(savename); write_1Dbinning(savename*"c", counts, extrema(boundaries)); end
    else
        if calc_mean
            weights_binned ./= counts 
        end
        if !additional_stats
            return counts, weights_binned
        else
            add_stats = Dict("count0" => sum(idx .== 0), "countN" => sum(idx.>Nbin), "weights_below_xmin" => sum(weights[idx.==0]), "weights_above_xmax" => sum(weights[idx.>Nbin]), "sum_weights" => sum(weights))
            return counts, weights_binned, add_stats
        end
        if !isnothing(savename); write_1Dbinning(savename*"c", counts, extrema(boundaries)); end
        if !isnothing(savename); write_1Dbinning(savename*"w", weights_binned, extrema(boundaries)); end
    end 
end 

function bin_1D!(counts::Vector{<:Int}, field::Vector{<:Real}, boundaries::Vector{<:Real}; show_progress::Bool = false, additional_stats::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(boundaries), field) #Ref() tells broadcasting. that this is the vector to be treated as a scalar
    Nbin = size(boundaries, 1) - 1
    @assert Nbin == size(counts,1)
    Nfield = size(field,1)
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    
    for i = 1:Nfield
        if (0 < idx[i] <= Nbin)
            counts[idx[i]] += 1
        end 
        if show_progress
            idx_p += 1
            Progressmeter.update!(P, idx_p)
        end 
    end
    if !additional_stats
        return counts
    else
        add_stats = Dict("count0" => sum(idx .== 0), "countN" => sum(idx.>Nbin))
        return counts, add_stats
    end 
    if !isnothing(savename); write_1Dbinning(savename*"c", counts, extrema(boundaries)); end
end 

function bin_1D!(counts::Vector{<:Int}, weights_binned::Vector{<:Real}, field::Vector{<:Real}, boundaries::Vector{<:Real}; weights::Union{Vector{<:Real},Nothing} = nothing, show_progress::Bool = false, additional_stats::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(boundaries), field) #Ref() tells broadcasting. that this is the vector to be treated as a scalar
    Nbin = size(boundaries, 1) - 1
    @assert Nbin == size(counts, 1) 
    @assert Nbin == size(weights_binned, 1)
    Nfield = size(field,1)
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    
    for i = 1:Nfield
        if (0 < idx[i] <= Nbin)
            counts[idx[i]] += 1
            if !isnothing(weights)
                weights_binned[idx[i]] += weights[i] 
            end 
        end 
        if show_progress
            idx_p += 1
            Progressmeter.update!(P, idx_p)
        end 
    end
    if additional_stats
        if isnothing(weights)
            add_stats = Dict("count0" => sum(idx .== 0), "countN" => sum(idx.>Nbin))
        else
            add_stats = Dict("count0" => sum(idx .== 0), "countN" => sum(idx.>Nbin), "weights_below_xmin" => sum(weights[idx.==0]), "weights_above_xmax" => sum(weights[idx.>N]), "sum_weights" => sum(weights))
        end 
        return add_stats
    end 
    if !isnothing(savename); write_1Dbinning(savename*"c", counts, extrema(boundaries)); end
    if !isnothing(savename)&&!isnothing(weights); write_1Dbinning(savename*"w", counts, extrema(boundaries)); end
end

function bin_2D(xfield::Vector{<:Real}, yfield::Vector{<:Real}, xboundaries::Vector{<:Real}, yboundaries::Vector{<:Real}; weights::Union{Vector{<:Real},Nothing} = nothing, calc_mean::Bool = false, show_progress::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(xboundaries), xfield) 
    idy = searchsortedlast.(Ref(yboundaries), yfield)
    Nbinx = size(xboundaries, 1) - 1
    Nbiny = size(yboundaries, 1) - 1
    @assert size(xfield, 1) == size(yfield, 1)
    if !isnothing(weights); @assert size(xfield, 1) == size(weights, 1); end
    Nfield = size(xfield, 1)
    counts = zeros(Int64, Nbinx, Nbiny)
    if !isnothing(weights)
        weights_binned = zeros(eltype(weights[1]), Nbinx, Nbiny)
    end 
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    for i = 1:Nfield
        if (0 < idx[i] <= Nbinx) && (0 < idy[i] <= Nbiny)
            counts[idx[i], idy[i]] += 1
            if !isnothing(weights)
                weights_binned[idx[i], idy[i]] += weights[i] 
            end 
        end 
        if show_progress
            idx_p += 1
            ProgressMeter.update!(P, idx_p)
        end 
    end 
    if isnothing(weights)
        if !isnothing(savename); write_2Dbinning(savename*"c", counts, extrema(xboundaries), extrema(yboundaries)); end
        return counts 
    else
        if calc_mean
            weights_binned ./= counts
        end 
        if !isnothing(savename); write_2Dbinning(savename*"c", counts, extrema(xboundaries), extrema(yboundaries)); end
        if !isnothing(savename); write_2Dbinning(savename*"w", weights, extrema(xboundaries), extrema(yboundaries)); end
        return counts, weights_binned
    end 
end 

function bin_2D!(counts::Matrix{<:Real}, xfield::Vector{<:Real}, yfield::Vector{<:Real}, xboundaries::Vector{<:Real}, yboundaries::Vector{<:Real}; show_progress::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(xboundaries), xfield) 
    idy = searchsortedlast.(Ref(yboundaries), yfield)
    Nbinx = size(xboundaries, 1) - 1
    Nbiny = size(yboundaries, 1) - 1
    @assert size(xfield, 1) == size(yfield, 1)
    if !isnothing(weights); @assert size(xfield, 1) == size(weights, 1); end
    Nfield = size(xfield, 1)
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    for i = 1:Nfield
        if (0 < idx[i] <= Nbinx) && (0 < idy[i] <= Nbiny)
            counts[idx[i], idy[i]] += 1
        end 
        if show_progress
            idx_p += 1
            ProgressMeter.update!(P, idx_p)
        end 
    end 
    if !isnothing(savename); write_2Dbinning(savename*"c", counts, extrema(xboundaries), extrema(yboundaries)); end
end 

function bin_2D!(counts::Matrix{<:Real}, weights_binned::Matrix{<:Real}, xfield::Vector{<:Real}, yfield::Vector{<:Real}, xboundaries::Vector{<:Real}, yboundaries::Vector{<:Real}; weights::Union{Vector{<:Real},Nothing} = nothing, calc_mean::Bool = false, show_progress::Bool = false, savename::Union{String, Nothing} = nothing)
    idx = searchsortedlast.(Ref(xboundaries), xfield) 
    idy = searchsortedlast.(Ref(yboundaries), yfield)
    Nbinx = size(xboundaries, 1) - 1
    Nbiny = size(yboundaries, 1) - 1
    @assert size(xfield, 1) == size(yfield, 1)
    @assert size(xfield, 1) == size(weights, 1)
    Nfield = size(xfield, 1)
    if show_progress
        P = Progress(Nfield)
        idx_p = 0
    end 
    for i = 1:Nfield
        if (0 < idx[i] <= Nbinx) && (0 < idy[i] <= Nbiny)
            counts[idx[i], idy[i]] += 1
            if !isnothing(weights)
                weights_binned[idx[i], idy[i]] += weights[i] 
            end 
        end 
        if show_progress
            idx_p += 1
            ProgressMeter.update!(P, idx_p)
        end 
    end 
    if calc_mean
        weights_binned ./= counts
    end 
    if !isnothing(savename); write_2Dbinning(savename*"c", counts, extrema(xboundaries), extrema(yboundaries)); end
    if !isnothing(savename)&&!isnothing(weights); write_2Dbinning(savename*"w", counts, extrema(xboundaries), extrema(yboundaries)); end
end


export bin_1D, bin_1D!
export bin_2D, bin_2D!
export write_1Dbinning, write_2Dbinning
export read_1Dbinning, read_2Dbinning

end # module MyBinning
