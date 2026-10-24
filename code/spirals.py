"""
Parity display of rotating spiral waves in the same glycolysis model as glyco.py,
  u_t = D lap u - u + v(a+u^2),   v_t = D lap v + b - v(a+u^2),   Neumann on [0,1]^2,
in its oscillatory regime: a=0.08, b=0.6 (the equilibrium is a Hopf-unstable focus), D_u = D_v = D = 1e-4,
dx=0.01 (101 nodes), dt=0.001. Two initial data on a circle of radius 0.2 around the equilibrium:
  seed:   phase = polar angle about the centre, one phase singularity -> one spiral;
  random: phase of a smoothed complex Gaussian field -> several spirals.
The field never converges, so by Proposition 6.1(3) the parity picture can never freeze.
At each table time: spiral cores (plaquettes where the phase of (u-u*, v-v*) winds by +-2 pi),
range of u, q TV_h, E_theta P_h (Monte-Carlo over 64 phases and the exact formula), deficit, largest
jump in quanta, and the flicker over one time unit (fraction of cells that changed colour, Monte-Carlo,
against the right side of (6.3)).
usage: python3.12 spirals.py [T=1000]   (about 6 min per run for T=1000)
"""
import sys, os, numpy as np
from pngio import write_gray
here = os.path.dirname(os.path.abspath(__file__)); fig = here + "/../figures"

a, b, D = 0.08, 0.6, 1e-4
N = 101; dx = 1.0/(N-1); dt = 1e-3; q = 1e4
T = float(sys.argv[1]) if len(sys.argv) > 1 else 1000
us, vs = b, b/(a+b*b)
fu, fv = -1+2*b*b/(a+b*b), a+b*b; gu, gv = -2*b*b/(a+b*b), -(a+b*b)
ev = np.linalg.eigvals(np.array([[fu, fv], [gu, gv]]))
print(f"equilibrium ({us}, {vs:.4f}); homogeneous eigenvalues {ev[0]:.4f}, {ev[1]:.4f}: "
      f"oscillatory, period {2*np.pi/abs(ev[0].imag):.2f}; Du = Dv, so no Turing mode")

def lap(w):
    P = np.pad(w, 1, mode='reflect')            # node-centred Neumann, ghost w_{-1} = w_1
    return (P[2:, 1:-1]+P[:-2, 1:-1]+P[1:-1, 2:]+P[1:-1, :-2]-4*w)/dx**2
def jumps(w): return np.concatenate([np.abs(np.diff(w, axis=0)).ravel(), np.abs(np.diff(w, axis=1)).ravel()])
def tri(x): y = np.mod(x, 2.0); return np.minimum(y, 2.0-y)
def parity(w, th=0.0): return np.floor(q*w+th).astype(np.int64) % 2
def perim(w, th):
    c = parity(w, th); return int(np.sum(c[1:] != c[:-1]) + np.sum(c[:, 1:] != c[:, :-1]))
def cores(u, v):                                 # winding number of the phase around each plaquette
    th = np.arctan2(v-vs, u-us)
    def d(x): return (x+np.pi) % (2*np.pi) - np.pi
    w = (d(th[1:, :-1]-th[:-1, :-1]) + d(th[1:, 1:]-th[1:, :-1])
         + d(th[:-1, 1:]-th[1:, 1:]) + d(th[:-1, :-1]-th[:-1, 1:]))
    n = np.rint(w/(2*np.pi)).astype(int); return int((n > 0).sum()), int((n < 0).sum())

def save_frames(w, name, t):
    s = 4
    par = np.kron((255*(1-parity(w))).astype(np.uint8), np.ones((s, s), np.uint8))
    lo, hi = w.min(), w.max()
    g = np.floor(31.999*(w-lo)/(hi-lo)).astype(np.uint8)*8
    write_gray(f"{fig}/spiral_{name}_parity_t{t:04d}.png", par)
    write_gray(f"{fig}/spiral_{name}_field_t{t:04d}.png", np.kron(g, np.ones((s, s), np.uint8)))

X, Y = np.meshgrid(np.linspace(0, 1, N), np.linspace(0, 1, N), indexing='ij')
for name in ("seed", "random"):
    rng = np.random.default_rng(1)
    if name == "seed":
        ph = np.arctan2(Y-0.5, X-0.5); r = 0.2*np.tanh(np.hypot(X-0.5, Y-0.5)/0.05)
    else:
        z = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
        K = np.fft.fftfreq(N); G = np.exp(-(K[:, None]**2+K[None, :]**2)*N*N/(2*3.0**2))
        ph = np.angle(np.fft.ifft2(np.fft.fft2(z)*G)); r = 0.2
    u = us + r*np.cos(ph); v = vs + r*np.sin(ph)
    rng2 = np.random.default_rng(0)
    print(f"\n{name}:\n{'t':>6} {'cores +/-':>9} {'range u':>8} {'qTV_h':>9} {'E_th P':>7} {'formula':>8} "
          f"{'deficit':>8} {'max qJ':>7} {'flip MC':>8} {'flip fml':>8}")
    every = int(round(100/dt)); lag = int(round(1/dt)); uprev = None
    for k in range(int(round(T/dt))+1):
        if k % every == every-lag: uprev = u.copy()  # state one time unit before the table time
        if k % every == 0:
            J = jumps(u); f = tri(q*J).sum(); Pm = np.mean([perim(u, th) for th in rng2.uniform(0, 1, 64)])
            if uprev is None: fl = flf = float('nan')
            else:
                fl = np.mean([(parity(u, th) != parity(uprev, th)).mean() for th in rng2.uniform(0, 1, 64)])
                flf = tri(q*np.abs(u-uprev)).mean()
            cp, cm = cores(u, v)
            print(f"{int(round(k*dt)):6d} {cp:4d}/{cm:<4d} {u.max()-u.min():8.3f} {q*J.sum():9.0f} {Pm:7.0f} {f:8.0f} "
                  f"{q*J.sum()-f:8.0f} {q*J.max():7.1f} {fl:8.4f} {flf:8.4f}", flush=True)
            if int(round(k*dt)) in (200, int(T)): save_frames(u, name, int(round(k*dt)))
        fuv = v*(a+u*u)
        u, v = u + dt*(D*lap(u) - u + fuv), v + dt*(D*lap(v) + b - fuv)
    print(f"final largest jump {jumps(u).max():.4f}: a faithful display needs q <= {1/jumps(u).max():.1f}")
