"""
Mode selection by linear stability in the glycolysis model of glyco.py: same a=0.1, b=0.85, Dv=8 Du,
grid, initial data and seed, for other values of Du. For each Du the eigenvalue problem for the Neumann
grid Laplacian (cos(n pi x) cos(m pi y), eigenvalue k^2) gives the unstable modes and their growth rates;
the simulation is then run to a steady state and its dominant Neumann cosine modes are read off. Pure
modes (n,0) and (0,n) are stripes, the limiting case of the spot modes (n,m), nm > 0.
Also reported: the steady state's largest jump (the display is aliased for every q above its inverse)
and the share of q TV_h carried by the deficit D_h at q = 1e4. Frames of u and its parity at T.
usage: python3.12 turing_modes.py Du [T=2000]   (dt = min(1e-3, 0.2 dx^2/Dv) for stability)
"""
import sys, os, numpy as np
from pngio import write_gray
here = os.path.dirname(os.path.abspath(__file__)); fig = here + "/../figures"

a, b = 0.1, 0.85; Du = float(sys.argv[1]); Dv = 8*Du
T = float(sys.argv[2]) if len(sys.argv) > 2 else 2000
N = 101; dx = 1.0/(N-1); dt = min(1e-3, 0.2*dx*dx/Dv); q = 1e4
us, vs = b, b/(a+b*b)
rng = np.random.default_rng(1)
u = us + 0.01*rng.uniform(size=(N, N)); v = vs + 0.01*rng.uniform(size=(N, N))

def lap(w):
    P = np.pad(w, 1, mode='reflect')
    return (P[2:, 1:-1]+P[:-2, 1:-1]+P[1:-1, 2:]+P[1:-1, :-2]-4*w)/dx**2
def jumps(w): return np.concatenate([np.abs(np.diff(w, axis=0)).ravel(), np.abs(np.diff(w, axis=1)).ravel()])
def tri(x): y = np.mod(x, 2.0); return np.minimum(y, 2.0-y)
def parity(w): return np.floor(q*w).astype(np.int64) % 2
def modes(w, k=3):                               # leading Neumann cosine modes, amplitude relative to the first
    E = np.concatenate([w, w[-2:0:-1]], 0); E = np.concatenate([E, E[:, -2:0:-1]], 1)
    F = np.abs(np.fft.fft2(E - E.mean()))[:N, :N].ravel(); i = np.argsort(F)[::-1][:k]
    return " ".join(f"{tuple(int(x) for x in np.unravel_index(j, (N, N)))}:{F[j]/F[i[0]]:.2f}" for j in i)

fu, fv = -1+2*b*b/(a+b*b), a+b*b; gu, gv = -2*b*b/(a+b*b), -(a+b*b)
def growth(n, m):
    k2 = (4/dx**2)*(np.sin(n*np.pi*dx/2)**2 + np.sin(m*np.pi*dx/2)**2)
    return np.linalg.eigvals(np.array([[fu-Du*k2, fv], [gu, gv-Dv*k2]])).real.max()
lam = sorted(((growth(n, m), (n, m)) for n in range(20) for m in range(n+1)), reverse=True)
print(f"Du={Du}  dt={dt:.2e}  unstable modes (n>=m, with (m,n) by symmetry): "
      + ", ".join(f"{k}:{l:.5f}" for l, k in lam if l > 0))
print(f"{'t':>6} {'range u':>9} {'leading modes':>34} {'max qJ':>8} {'D_h/qTV':>8}")
every = int(round(250/dt)); steps = int(round(T/dt)); uold = None
for k in range(steps+1):
    if k == steps - int(round(100/dt)): uold = u.copy()
    if k % every == 0 or k == steps:
        J = jumps(u); tv = q*J.sum()
        print(f"{k*dt:6.0f} {u.max()-u.min():9.3e} {modes(u):>34} {q*J.max():8.2f} {(tv-tri(q*J).sum())/tv:8.4f}", flush=True)
    fuv = v*(a+u*u)
    u, v = u + dt*(Du*lap(u) - u + fuv), v + dt*(Dv*lap(v) + b - fuv)
J = jumps(u)
print(f"steady: change over the last 100 time units {np.abs(u-uold).max():.1e}; largest jump {J.max():.4f}, "
      f"aliased for every q > {1/J.max():.1f}")
s = 4; tag = f"{Du:g}".replace(".", "p")
lo, hi = u.min(), u.max(); g = np.floor(31.999*(u-lo)/(hi-lo)).astype(np.uint8)*8
write_gray(f"{fig}/modes_Du{tag}_field.png", np.kron(g, np.ones((s, s), np.uint8)))
write_gray(f"{fig}/modes_Du{tag}_parity.png", np.kron((255*(1-parity(u))).astype(np.uint8), np.ones((s, s), np.uint8)))
