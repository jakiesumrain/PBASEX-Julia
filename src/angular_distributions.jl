module AngularDistributions

using ..MathUtils: leg

"""
    PolarBin(low, high)

Request the mean density in a polar sector from the fitted central slice.

# Arguments
- `low`, `high`: polar edges in degrees, with 0 ≤ low < high ≤ 180.

# Returns
A bin for the `angles` keyword of `pbasex_counts` or `pbasex_shots`.
"""
struct PolarBin
    low::Float64
    high::Float64
    function PolarBin(low::Real, high::Real)
        0 <= low < high <= 180 && cosd(Float64(low)) > cosd(Float64(high)) ||
            throw(ArgumentError("Polar bin edges must span a positive solid angle within 0 to 180 degrees"))
        new(low, high)
    end
end

function requested_angles(angles, windows, normalize_angular)
    if isnothing(angles)
        normalize_angular && throw(ArgumentError("normalize_angular requires angles"))
        return nothing
    end
    angles isa Union{AbstractVector,Tuple} && !isempty(angles) &&
        all(a -> a isa PolarBin || (a isa Real && isfinite(a) && 0 <= a <= 180), angles) ||
        throw(ArgumentError("Supply polar angles in [0, 180] or PolarBin values"))
    isempty(windows) && throw(ArgumentError("Supply at least one energy window with angles"))
    if any(a -> a isa PolarBin, angles)
        return Union{Float64,PolarBin}[a isa PolarBin ? a : Float64(a) for a in angles]
    end
    return collect(Float64, angles)
end

slice_factor(order, angle::Real) = leg(order, cosd(angle))

# Integrate the angular part of the native slice basis over solid angle.
# Separability lets the window's radial integral and this integral commute.
# Apply this linear response before propagating Poisson errors or summarizing draws.
function slice_factor(order, bin::PolarBin)
    iszero(order) && return 1.0
    a, b = cosd(bin.high), cosd(bin.low)
    primitive(x) = (leg(order+1, x) - leg(order-1, x)) / (2order+1)
    return (primitive(b) - primitive(a)) / (b-a)
end

# Each column maps the integrated Legendre components to dN/dΩ at one angle.
function angular_grid(angles, orders, ::Type{T}) where T
    isnothing(angles) && return nothing
    projection = T[slice_factor(order, a) / (4π) for order in orders, a in angles]
    return (; angles, projection)
end

end # module AngularDistributions
