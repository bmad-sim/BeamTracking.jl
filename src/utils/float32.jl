# The number type of the arithmetic of T: the lane type of a SIMD.Vec and the value type of a
# ForwardDiff.Dual, recursively (a nested Dual of Float32, e.g. for second derivatives, computes in
# Float32), else T itself (Float64, TPS). The single precision code paths decide by it
base_type(::Type{T}) where {T} = T
base_type(::Type{SIMD.Vec{N,T}}) where {N,T} = base_type(T)
base_type(::Type{ForwardDiff.Dual{Tag,V,N}}) where {Tag,V,N} = base_type(V)

@generated function c_light(::Type{T}) where {T}
  c = C_LIGHT
  TS = base_type(eltype(T))
  if TS == Float32 || TS == Float16
    c = TS(c)
  end
  return :($c)
end

@generated function one_half(::Type{T}) where {T}
  h = 1/2
  TS = base_type(eltype(T))
  if TS == Float32 || TS == Float16
    h = TS(h)
  end
  return :($h)
end

function float_type(::Type{T}) where {T}
  TS = base_type(eltype(T))
  if TS == Float32 || TS == Float16
    return TS
  else # Includes TPSA, Duals, etc.
    return Float64
  end
end