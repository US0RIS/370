"""Hard-target sensitivity of TRMM PR (post-2001 boost) and GPM KuPR to a B777 at FL350 (for the record:
coverage, not sensitivity, closes this lead -- see README).  Point target at beam centre in one range gate:
 eta_equiv = sigma / V_eff,  V_eff = pi * (R*theta)^2 * dr / (8 ln2)   (Probert-Jones Gaussian beam)
 Ze = eta * lambda^4 / (pi^5 |K|^2)."""
import numpy as np
def ze_dbz(sigma, lam, footprint_m, dr_m, K2=0.925):
    V=np.pi*footprint_m**2*dr_m/(8*np.log(2)); eta=sigma/V
    return 10*np.log10(eta*lam**4/(np.pi**5*K2)*1e18), V
for name,lam,fp,dr,zmin in [('TRMM PR 13.8 GHz (402 km)',0.02173,5000.,250.,17.0),('GPM KuPR 13.6 GHz',0.02205,5200.,250.,13.0)]:
    print(name)
    for s in [1,10,30,100,300,1000,1e4,1e6]:
        z,V=ze_dbz(s,lam,fp,dr); print('   sigma %8.0f m2 -> Ze %5.1f dBZ  (%s Zmin %.0f)'%(s,z,'DETECT' if z>=zmin else 'below',zmin))
    smin=10**((zmin-ze_dbz(1,lam,fp,dr)[0])/10); print('   minimum detectable point-target sigma ~ %.0f m2'%smin)
# fuselage barrel as a cylinder viewed near broadside from above: sigma0 = 2 pi a L^2 / lambda, sinc^2 envelope
lam=0.02173; a=3.1; L=40.0; k=2*np.pi/lam; s0=2*np.pi*a*L**2/lam
print('fuselage broadside peak %.2e m2 (%.0f dBsm); null-to-null lobe +-%.3f deg'%(s0,10*np.log10(s0),np.degrees(lam/L)))
g=np.radians(np.linspace(0.001,10,100000)); env=s0*np.minimum(1,0.5/(k*L*np.sin(g))**2)
gmax=np.degrees(g[env>=220].max()); print('envelope >= 220 m2 (PR threshold) for |gamma| < %.2f deg'%gmax)
# probability that the line of sight lies within that cone, PR scan +-17 deg, aircraft pitch 1-4 deg, random heading
rng=np.random.default_rng(1); n=10**6
th=np.radians(rng.uniform(-17,17,n)); psi=rng.uniform(0,2*np.pi,n); p=np.radians(rng.uniform(1,4,n))
dot=np.sin(th)*np.cos(p)*np.cos(psi)+np.cos(th)*np.sin(p)
print('P(fuselage within detectable lobe | aircraft inside PR swath) = %.3f'%np.mean(np.abs(dot)<np.sin(np.radians(gmax))))
