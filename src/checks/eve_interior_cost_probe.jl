# Timings and comparisons behind the vault note "EVE interior velocity kernel and the redo of Figs. 8-9":
# present theta kernels against the single k-integral form, cost as tau -> 0, tau = 1e-4 tau_R against 0+.
# Run from the repo root: julia --project=. src/checks/eve_interior_cost_probe.jl
using QuadGK, SpecialFunctions, Printf
include(joinpath(pwd(),"src/models/viscous.jl")); include(joinpath(pwd(),"src/models/maxwell.jl"))
include(joinpath(pwd(),"src/parameters.jl")); include(joinpath(pwd(),"src/halfspace.jl"))
b=0.662; ell=a_nom*tau_R
@printf("a=%.3e m/s tau_R=%.3f yr ell=a tau_R=%.1f km, a*(1e-4 tau_R)=%.2f m, a*(1e-3 tau_R)=%.2f m; zoom dx=%.1f m dz=%.1f m\n",a_nom,tau_R/yr,ell/1e3,a_nom*1e-4*tau_R,a_nom*1e-3*tau_R,20e3/399,10e3/239)
hx(x,z,V)=quadgk(t->(2/pi)*sin(t)^2*V(x-z*tan(t)),-pi/2,pi/2;maxevals=500)[1]
hz(x,z,V)=quadgk(t->(2/pi)*sin(t)*cos(t)*V(x-z*tan(t)),-pi/2,pi/2;maxevals=500)[1]
# direct k-integrals, interior (order of integration exchanged)
function seg(f,x,kmax;rtol=1e-9)
  ax=abs(x); n= ax>0 ? min(floor(Int,kmax*ax/pi),4000) : 0
  pts= n>0 ? [i*pi/ax for i in 1:n] : Float64[]
  s=[0.0;pts;kmax]; sum(quadgk(f,s[i],s[i+1];rtol=rtol,atol=1e-16)[1] for i in 1:length(s)-1)
end
al(k)=a_nom*k/(1+ell*k)
kmax(z,τ)=50/z
vx_step(x,z,τ)=(b*a_nom/pi)*seg(k->sin(k*x)*(1-k*z)*exp(-k*z-al(k)*τ)/(1+ell*k),x,kmax(z,τ))
vz_step(x,z,τ)=-(b*a_nom/pi)*seg(k->cos(k*x)*k*z*exp(-k*z-al(k)*τ)/(1+ell*k),x,kmax(z,τ))
T=5*tau_R; Vp=b/T
G(k,τ)=exp(-al(k)*τ)/(-expm1(-al(k)*T))
vx_rss(x,z,τ)=(b*a_nom/pi)*seg(k->sin(k*x)*(1-k*z)*exp(-k*z)*G(k,τ)/(1+ell*k),x,kmax(z,τ))
vz_rss(x,z,τ)=-(b*a_nom/pi)*seg(k->cos(k*x)*k*z*exp(-k*z)*G(k,τ)/(1+ell*k),x,kmax(z,τ))
# split STEP surface velocity (analogue of get_v_css_maxwell_split)
function v_step_split(x,τ)
  x==0 && return 0.0
  Ginf=exp(-τ/tau_R)
  rem(k)=sin(k*x)*(exp(-al(k)*τ)/(1+ell*k)-Ginf/(ell*k))
  val=_segmented_quadgk(rem,1e4/ell,x)
  sign(x)*b*Ginf/(2*tau_R)+(b*a_nom/pi)*val
end
nd=tau_R/b
pts=[(20e3,50e3),(3e3,2e3),(100.0,42.0),(200e3,1.26e3),(1e3,5e3)]
println("\n== 1. Direct k-form vs theta-kernel (capped 500), tau=0.25 tau_R, STEP. |v|*tau_R/b")
for (x,z) in pts
  τ=0.25*tau_R; V(xp)=get_v_relax(xp,τ,b,a_nom,tau_R)
  t1=@elapsed (a1=hx(x,z,V);a2=hz(x,z,V)); t2=@elapsed (c1=vx_step(x,z,τ);c2=vz_step(x,z,τ))
  @printf(" (%8.0f,%7.0f) theta: %.6e (%.3fs) k: %.6e (%.5fs) rel diff %.1e\n",x,z,hypot(a1,a2)*nd,t1,hypot(c1,c2)*nd,t2,abs(hypot(a1,a2)/hypot(c1,c2)-1))
end
println("\n== 2. Cost of the direct k-form as tau -> 0 (STEP), seconds per point (two components)")
for m in (1e-5,1e-4,1e-3,0.25,1.0,3.0), (x,z) in ((20e3,50e3),(200e3,1.26e3),(100.0,42.0))
  t=@elapsed (vx_step(x,z,m*tau_R);vz_step(x,z,m*tau_R)); @printf("  tau=%.0e tau_R (%8.0f,%6.0f): %.5f s\n",m,x,z,t)
end
println("\n== 3. Cost of one surface call get_v_relax vs split, tau=1e-4 tau_R")
for x in (100.0,3e3,20e3,200e3)
  τ=1e-4*tau_R
  t1=@elapsed v1=get_v_relax(x,τ,b,a_nom,tau_R); t2=@elapsed v2=v_step_split(x,τ)
  @printf("  x=%8.0f get_v_relax %.6e (%.3fs)  split %.6e (%.5fs) 0+ %.6e\n",x,v1*nd,t1,v2*nd,t2,get_v_relax_0plus(x,b,a_nom,tau_R)*nd)
end
println("\n== 4. tau=1e-4 tau_R vs tau=0+ (surface, split)")
for x in (10.0,100.0,1e3,20e3,300e3)
  v=v_step_split(x,1e-4*tau_R); v3=v_step_split(x,1e-3*tau_R); v0=get_v_relax_0plus(x,b,a_nom,tau_R)
  @printf("  x=%8.0f rel(1e-4 vs 0+) %.1e  rel(1e-3 vs 0+) %.1e\n",x,abs(v/v0-1),abs(v3/v0-1))
end
println("\n== 5. RSS: closed (k_limit_scale=1, used in the figure) vs split, surface, T=5 tau_R; |rel diff|")
for ph in (0.2,0.4,0.6,0.8,0.99), x in (100.0,3e3,20e3,200e3)
  τ=ph*T; c=get_v_css_maxwell_closed(x,τ,b,Vp,a_nom,tau_R); s=get_v_css_maxwell_split(x,τ,b,Vp,a_nom,tau_R)
  @printf("  %.2fT x=%8.0f  %.1e\n",ph,x,abs(c/s-1))
end
println("\n== 6. RSS interior direct k-form cost and agreement (capped theta on split), tau=2e-5 T = 1e-4 tau_R")
for (x,z) in ((20e3,50e3),(3e3,2e3),(100.0,42.0))
  τ=1e-4*tau_R; V(xp)=get_v_css_maxwell_split(xp,τ,b,Vp,a_nom,tau_R)
  t1=@elapsed (a1=hx(x,z,V);a2=hz(x,z,V)); t2=@elapsed (c1=vx_rss(x,z,τ);c2=vz_rss(x,z,τ))
  @printf(" (%8.0f,%6.0f) theta+split %.6e (%.2fs) k %.6e (%.5fs) rel %.1e\n",x,z,hypot(a1,a2)/Vp,t1,hypot(c1,c2)/Vp,t2,abs(hypot(a1,a2)/hypot(c1,c2)-1))
end
flush(stdout)
println("\n== 7. Current path: one interior kernel with get_v_relax at tau=1e-4 tau_R")
let τ=1e-4*tau_R; V(xp)=get_v_relax(xp,τ,b,a_nom,tau_R)
  t=@elapsed (a=hx(20e3,50e3,V);c=hz(20e3,50e3,V)); @printf(" (20km,50km) %.6e  %.1f s  direct k %.6e\n",hypot(a,c)*nd,t,hypot(vx_step(20e3,50e3,τ),vz_step(20e3,50e3,τ))*nd)
end
