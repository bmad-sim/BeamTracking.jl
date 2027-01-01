# A second TPSA library for the tests: the series of GTPSA in types of its own, without the supertypes of TPSAInterface, and with the
# methods that it asks for ("Implementing the interface") and no others. What does not go through the interface fails with it
module WrappedTPSA
import TPSAInterface as TI
using GTPSA: GTPSA, Descriptor, TPS, TPS64, ComplexTPS64
struct Def; d::Descriptor; end                                              # its definition ("init")
struct Re <: Real;  t::TPS64{GTPSA.Dynamic}; end
struct Cx <: Number; t::ComplexTPS64{GTPSA.Dynamic}; end
const W = Union{Re,Cx}; const R = Union{AbstractFloat,Integer,Rational,AbstractIrrational}; const P = Union{R,Complex{<:R}}
w(t::TPS64) = Re(t); w(t::ComplexTPS64) = Cx(t); w(x) = x
u(x::W) = x.t; u(x::AbstractArray{<:W}) = map(u, x); u(x) = x
Re(x::Real) = Re(TPS64{GTPSA.Dynamic}(x)); Re(x::Re) = x
Cx(x::Number) = Cx(ComplexTPS64{GTPSA.Dynamic}(x)); Cx(x::Re) = Cx(complex(x.t)); Cx(x::Cx) = x
Base.convert(::Type{Re}, x::Real) = Re(x); Base.convert(::Type{Cx}, x::Number) = Cx(x)
Base.promote_rule(::Type{Re}, ::Type{<:Union{AbstractFloat,Integer,Rational,AbstractIrrational}}) = Re
Base.promote_rule(::Type{Re}, ::Type{Cx}) = Cx
Base.promote_rule(::Type{Cx}, ::Type{<:Union{Real,Complex}}) = Cx
Base.promote_rule(::Type{Re}, ::Type{<:Complex}) = Cx
for f in (:+, :-, :*, :/, :^, :atan)
  for (A, B) in ((:Re, :Re), (:Re, :Cx), (:Cx, :Re), (:Cx, :Cx), (:Re, :R), (:R, :Re), (:Re, :(Complex{<:R})), (:(Complex{<:R}), :Re), (:Cx, :P), (:P, :Cx)); @eval Base.$f(a::$A, b::$B) = w(GTPSA.$f(u(a), u(b))); end
end
Base.:^(a::Re, n::Integer) = w(a.t^n); Base.:^(a::Cx, n::Integer) = w(a.t^n)
for f in (:+, :-, :sqrt, :exp, :log, :sin, :cos, :tan, :sinh, :cosh, :tanh, :asin, :acos, :atan, :asinh, :acosh, :atanh, :abs, :inv, :real, :imag,
          :conj, :angle, :complex, :zero, :one)
  @eval Base.$f(a::W) = w($f(a.t))
end
Base.float(a::W) = a
for f in (:isfinite, :isnan, :isinf); @eval Base.$f(a::W) = $f(a.t); end
for f in (:(==), :isequal, :<, :isless, :<=)
  for (A, B) in ((:Re, :Re), (:Re, :Cx), (:Cx, :Re), (:Cx, :Cx), (:Re, :R), (:R, :Re), (:Re, :(Complex{<:R})), (:(Complex{<:R}), :Re), (:Cx, :P), (:P, :Cx)); @eval Base.$f(a::$A, b::$B) = $f(u(a), u(b)); end
end
Base.hash(a::W, h::UInt) = hash(a.t, h); Base.deepcopy_internal(a::W, d::IdDict) = w(copy(a.t)); Base.copy(a::W) = w(copy(a.t))
Base.zero(::Type{Re}) = Re(0.0); Base.one(::Type{Re}) = Re(1.0); Base.zero(::Type{Cx}) = Cx(0.0); Base.one(::Type{Cx}) = Cx(1.0)
TI.is_tps(::Type{Re}) = TI.IsTPS(); TI.is_tps(::Type{Cx}) = TI.IsTPS()
TI.numtype(::Type{Re}) = Float64; TI.numtype(::Type{Cx}) = ComplexF64
TI.getinit(a::W) = Def(TI.getinit(a.t))
TI.init_tps(::Type{Float64}, d::Def) = Re(TI.init_tps(Float64, d.d)); TI.init_tps(::Type{ComplexF64}, d::Def) = Cx(TI.init_tps(ComplexF64, d.d))
TI.init_tps_type(::Type{Float64}, ::Def) = Re; TI.init_tps_type(::Type{ComplexF64}, ::Def) = Cx
for f in (:ndiffs, :totalord, :nmonos); @eval TI.$f(d::Def) = TI.$f(d.d); end
TI.isvalidm(d::Def, mono) = TI.isvalidm(d.d, mono)
TI.scalar(a::W) = TI.scalar(a.t); TI.geti(a::W, i::Integer) = TI.geti(a.t, i); TI.getm(a::W, m) = TI.getm(a.t, m)
TI.seti!(a::W, v, i::Integer) = TI.seti!(a.t, v, i); TI.setm!(a::W, v, m) = TI.setm!(a.t, v, m)
TI.clear!(a::W) = (TI.clear!(a.t); a); TI.cycle!(a::W, i::Integer; kw...) = TI.cycle!(a.t, i; kw...)
TI.copy_tps!(a::W, b) = (TI.copy_tps!(a.t, u(b)); a); TI.norm_tps(a::W) = TI.norm_tps(a.t)
for f in (:getord!, :cutord!); @eval TI.$f(a::W, b::W, o) = (TI.$f(a.t, b.t, o); a); end
TI.deriv!(a::W, b::W, i) = (TI.deriv!(a.t, b.t, i); a)
for f in (:add!, :sub!, :mul!, :div!, :pow!); @eval TI.$f(a::W, b, c) = (TI.$f(a.t, u(b), u(c)); a); end
for f in (:sincu, :sinhcu, :asincu, :sincosq); @eval TI.$f(a::W) = map(w, TI.$f(a.t)); end
TI.sincu(a::W) = w(TI.sincu(a.t)); TI.sinhcu(a::W) = w(TI.sinhcu(a.t)); TI.asincu(a::W) = w(TI.asincu(a.t))
const A = AbstractArray{<:W}
TI.compose!(m::Union{W,A}, m2::Union{W,A}, m1::Union{W,A}) = (TI.compose!(u(m), u(m2), u(m1)); m)
TI.inv!(m::A, m1::A) = (TI.inv!(u(m), u(m1)); m); TI.pminv!(m::A, m1::A, v) = (TI.pminv!(u(m), u(m1), v); m)
TI.fgrad!(g::W, F::A, h::W) = (TI.fgrad!(g.t, u(F), h.t); g); TI.liebra!(G::A, F::A, H::A) = (TI.liebra!(u(G), u(F), u(H)); G)
end
