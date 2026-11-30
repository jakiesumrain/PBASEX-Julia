module AngularDistributions

using ..MathUtils: leg

function requested_angles(angles, windows, normalize_angular)
    if isnothing(angles)
        normalize_angular && throw(ArgumentError("normalize_angular requires angles"))
        return nothing
    end
    angles isa Union{AbstractVector,Tuple} && !isempty(angles) &&
        all(angle -> angle isa Real && isfinite(angle) && 0 <= angle <= 180, angles) ||
        throw(ArgumentError("angles must be a nonempty vector, range, or tuple of degrees in [0, 180]"))
    isempty(windows) && throw(ArgumentError("Supply at least one energy window with angles"))
    return collect(Float64, angles)
end

# Each column maps the integrated Legendre components to dN/dΩ at one angle.
function angular_grid(angles, orders, ::Type{T}) where T
    isnothing(angles) && return nothing
    cosine = cosd.(angles)
    projection = [leg(order, T(u)) / (4 * T(π)) for order in orders, u in cosine]
    return (; angles, projection)
end

end # module AngularDistributions
