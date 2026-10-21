"""Exploratory prototype for docs/design/phu_geometry_derivatives.md (not library code).

Compares (i) exact resolvent / divided-difference projector derivatives from
analytic Hamiltonian jets, (ii) high-order stencils + Richardson, and
(iii) periodic FFT derivatives, on Q1-family two-band models and random
3- and 4-band Fourier Hamiltonians.
"""
import itertools, math, time, sys, json
import numpy as np

rng = np.random.default_rng(20261020)

# ---------------------------------------------------------------- models
class FourierH:
    """H(k) = sum_nu M_nu exp(i nu.k), M_{-nu} = M_nu^dagger. Exact jets."""
    def __init__(self, terms):
        self.terms = terms  # list of (nu (2,), M (nb,nb)) including conjugates
        self.nb = terms[0][1].shape[0]

    def jet(self, kx, ky, idx=()):
        out = np.zeros(kx.shape + (self.nb, self.nb), complex)
        for nu, M in self.terms:
            fac = np.prod([1j*nu[i] for i in idx]) if idx else 1.0
            if fac == 0: continue
            out += (fac*np.exp(1j*(nu[0]*kx+nu[1]*ky)))[..., None, None]*M
        return out

def s2_model(p):
    """Q1 S2 family written as a Fourier Hamiltonian."""
    sx = np.array([[0,1],[1,0]],complex); sy = np.array([[0,-1j],[1j,0]]); sz = np.diag([1.,-1]).astype(complex); I = np.eye(2,dtype=complex)
    comp = []  # (coef, nu, kind, matrix)
    s = p['s']
    comp += [(p['a'],(1,0),'sin',I),(p['b'],(0,1),'sin',I),(p['c'],(1,1),'sin',I)]
    comp += [(s*p['tx'],(1,0),'sin',sx),(s*p['u'],(1,1),'sin',sx)]
    comp += [(s*p['ty'],(0,1),'sin',sy),(s*p['v'],(1,-1),'sin',sy)]
    comp += [(s*p['m'],(0,0),'cos',sz),(s*p['zx'],(1,0),'cos',sz),(s*p['zy'],(0,1),'cos',sz),(s*p['zm'],(1,1),'cos',sz)]
    terms = {}
    def add(nu, M):
        key = tuple(nu); terms[key] = terms.get(key, 0) + M
    for c, nu, kind, M in comp:
        nu = np.array(nu)
        if kind == 'sin':   # sin = (e^{i}-e^{-i})/(2i)
            add(nu, c*M/(2j)); add(-nu, -c*M/(2j))
        else:
            if not nu.any(): add(nu, c*M)
            else: add(nu, c*M/2); add(-nu, c*M/2)
    return FourierH([(np.array(k), v) for k, v in terms.items()])

def random_model(nb, seed, gap_shift):
    r = np.random.default_rng(seed)
    terms = {}
    D = np.diag(np.linspace(-gap_shift, gap_shift, nb)).astype(complex)
    terms[(0,0)] = D
    for nu in [(1,0),(0,1),(1,1),(1,-1),(2,0),(0,2)]:
        A = (r.normal(size=(nb,nb))+1j*r.normal(size=(nb,nb)))*0.35/(1+abs(nu[0])+abs(nu[1]))
        terms[nu] = terms.get(nu,0)+A
        terms[tuple(-np.array(nu))] = terms.get(tuple(-np.array(nu)),0)+A.conj().T
    return FourierH([(np.array(k), v) for k, v in terms.items()])

# ------------------------------------------- (i) exact divided differences
def ordered_set_partitions(seq):
    seq = list(seq)
    if not seq:
        yield []; return
    n = len(seq)
    # assign each position a block label, blocks ordered by label; labels must be surjective onto 0..k-1
    for k in range(1, n+1):
        for labels in itertools.product(range(k), repeat=n):
            if len(set(labels)) != k: continue
            yield [tuple(seq[i] for i in range(n) if labels[i] == b) for b in range(k)]

def coeff_tensor(E, n, r):
    """c[..., m0..mr] = (1/2 pi i) oint_{E_n} prod_j 1/(z-E_mj) dz."""
    nb = E.shape[-1]
    C = np.zeros(E.shape[:-1] + (nb,)*(r+1))
    En = E[..., n]
    for ms in itertools.product(range(nb), repeat=r+1):
        p = sum(1 for m in ms if m == n)
        if p == 0: continue
        x = [1.0/(En - E[..., m]) for m in ms if m != n]
        f = np.prod(x, axis=0) if x else np.ones_like(En)
        # complete homogeneous symmetric polynomial h_{p-1}(x)
        h = np.ones_like(En) if p == 1 else sum(np.prod([x[i] for i in comb], axis=0) for comb in itertools.combinations_with_replacement(range(len(x)), p-1)) if x else np.zeros_like(En)
        C[(Ellipsis,)+ms] = (-1)**(p-1)*f*h
    return C

def exact_dP(model, kx, ky, n, idx_list):
    """Return eigenbasis U, P_n and dict idx->d^idx P_n (in the original basis)."""
    H = model.jet(kx, ky)
    E, U = np.linalg.eigh(H)
    Ud = np.swapaxes(U.conj(), -1, -2)
    cache = {}
    def A(B):
        key = tuple(sorted(B))
        if key not in cache: cache[key] = Ud @ model.jet(kx, ky, key) @ U
        return cache[key]
    Ccache = {}
    out = {}
    for idx in idx_list:
        tot = 0
        for blocks in ordered_set_partitions(idx):
            r = len(blocks)
            if r not in Ccache: Ccache[r] = coeff_tensor(E, n, r)
            C = Ccache[r]
            mats = [A(B) for B in blocks]
            # sum_{m} C[a,m1..,b] A1[a,m1] A2[m1,m2]...
            letters = 'abcdefgh'[:r+1]
            spec = '...'+letters+',' + ','.join('...'+letters[j]+letters[j+1] for j in range(r)) + '->...'+letters[0]+letters[-1]
            tot = tot + np.einsum(spec, C, *mats)
        out[idx] = U @ tot @ Ud
    P = U[..., :, n, None]*U[..., :, n].conj()[..., None, :]
    return P, out, E

# --------------------------------------------------- (iii) FFT derivatives
def fft_deriv(F, order_x, order_y, N):
    k = np.fft.fftfreq(N, d=1.0/N)  # integer wavenumbers (period 2 pi)
    out = np.fft.fft2(F, axes=(0,1))
    for ax, o in ((0,order_x),(1,order_y)):
        if o == 0: continue
        kk = k.copy()
        if o % 2 == 1: kk[N//2] = 0.0
        shape = [1]*F.ndim; shape[ax] = N
        out = out*((1j*kk)**o).reshape(shape)
    return np.fft.ifft2(out, axes=(0,1))

def tr(a): return np.trace(a, axis1=-2, axis2=-1)

def objects_from_dP(P, d1, d2):
    """Table I rank<=3 objects from P, dP (dict a), d2P (dict (i,j))."""
    ax = (0,1)
    d1 = {i: d1[(i,)] for i in ax}
    g = {(i,j): 0.5*tr(d1[i]@d1[j]).real for i in ax for j in ax}
    Om = {(i,j): (1j*tr(P@(d1[i]@d1[j]-d1[j]@d1[i]))).real for i in ax for j in ax}
    Q3 = {(a,i,j): tr(P@d1[a]@d2[tuple(sorted((i,j)))]) for a in ax for i in ax for j in ax}
    return g, Om, Q3

# ------------------------------------------------------------- experiments
def grid(N):
    pts = -np.pi + 2*np.pi*np.arange(N)/N
    return np.meshgrid(pts, pts, indexing='ij')

def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(b)), 1e-300))

def analytic_q1(x, y, p):
    """Copy of the collaborator's normalized-d diagnostic (q1_discovery_geometry.analytic)."""
    s,tx,ty,u,v,m,zx,zy,zm=(p[k] for k in ('s','tx','ty','u','v','m','zx','zy','zm'))
    d=s*np.stack((tx*np.sin(x)+u*np.sin(x+y),ty*np.sin(y)+v*np.sin(x-y),m+zx*np.cos(x)+zy*np.cos(y)+zm*np.cos(x+y)),axis=-1)
    dx=s*np.stack((tx*np.cos(x)+u*np.cos(x+y),v*np.cos(x-y),-zx*np.sin(x)-zm*np.sin(x+y)),axis=-1)
    dy=s*np.stack((u*np.cos(x+y),ty*np.cos(y)-v*np.cos(x-y),-zy*np.sin(y)-zm*np.sin(x+y)),axis=-1)
    dxx=s*np.stack((-tx*np.sin(x)-u*np.sin(x+y),-v*np.sin(x-y),-zx*np.cos(x)-zm*np.cos(x+y)),axis=-1)
    dxy=s*np.stack((-u*np.sin(x+y),v*np.sin(x-y),-zm*np.cos(x+y)),axis=-1)
    dot=lambda a,b:np.sum(a*b,axis=-1,keepdims=True)
    r=np.sqrt(dot(d,d));rx,ry=dot(d,dx)/r,dot(d,dy)/r
    rxx=(dot(dx,dx)+dot(d,dxx)-rx*rx)/r;rxy=(dot(dx,dy)+dot(d,dxy)-rx*ry)/r
    nx,ny=dx/r-d*rx/r**2,dy/r-d*ry/r**2
    nxx=dxx/r-(2*dx*rx+d*rxx)/r**2+2*d*rx*rx/r**3
    nxy=dxy/r-(dx*ry+dy*rx+d*rxy)/r**2+2*d*rx*ry/r**3
    return dict(gxx=(dot(nx,nx)/4)[...,0],gxy=(dot(nx,ny)/4)[...,0],
        dgxy=((dot(nxx,ny)+dot(nx,nxy))/4)[...,0],dygxx=(dot(nx,nxy)/2)[...,0],gap=2*r[...,0])

H1 = {"s": 0.85, "tx": 0.9, "ty": 1.1, "u": 0.15, "v": -0.1, "m": 3.35, "zx": 0.9, "zy": 0.75, "zm": 0.2, "a": 0.16, "b": -0.11, "c": 0.08}
CHERN = dict(H1, m=1.0)        # |m| < zx+zy+zm -> Chern phase, small gaps
SMALLGAP = dict(H1, m=1.95)    # trivial phase (C = 0), min gap 0.85

IDX1 = [(0,),(1,)]
IDX2 = [(0,0),(0,1),(1,1)]
IDX3 = [(0,0,0),(0,0,1),(0,1,1),(1,1,1)]

def run_exact(model, N, n=0):
    x, y = grid(N)
    t = time.perf_counter()
    P, d, E = exact_dP(model, x, y, n, IDX1+IDX2+IDX3)
    return P, d, E, time.perf_counter()-t

def run_fft(model, N, n=0):
    x, y = grid(N)
    t = time.perf_counter()
    E, U = np.linalg.eigh(model.jet(x, y))
    P = U[..., :, n, None]*U[..., :, n].conj()[..., None, :]
    d = {}
    for idx in IDX1+IDX2+IDX3:
        d[idx] = fft_deriv(P, idx.count(0), idx.count(1), N)
    return P, d, E, time.perf_counter()-t

def stencil_weights(order, deriv, h):
    """Central finite-difference weights on 2*r+1 points for given derivative."""
    r = order//2 + (deriv+1)//2 - 1 if False else (order + deriv - 1)//2
    pts = np.arange(-r, r+1)
    A = np.vander(pts, increasing=True).T
    b = np.zeros(len(pts)); b[deriv] = math.factorial(deriv)
    w = np.linalg.solve(A, b)
    return pts, w/h**deriv

def run_stencil(model, kpts, idx, h, order=8, n=0):
    """d^idx P at kpts via tensor-product central stencils (exact eigh at each shift)."""
    cx, cy = idx.count(0), idx.count(1)
    px, wx = stencil_weights(order, cx, h) if cx else (np.array([0]), np.array([1.0]))
    py, wy = stencil_weights(order, cy, h) if cy else (np.array([0]), np.array([1.0]))
    tot = 0
    for i, a in zip(px, wx):
        for j, b in zip(py, wy):
            E, U = np.linalg.eigh(model.jet(kpts[0]+i*h, kpts[1]+j*h))
            P = U[..., :, n, None]*U[..., :, n].conj()[..., None, :]
            tot = tot + a*b*P
    return tot

if __name__ == '__main__':
    res = {}
    # sanity: model reproduces collaborator matrices for H1
    from qgeom.benchmarks.q1_two_band.q1_discovery_model import matrices
    x, y = grid(64)
    M = matrices(x, y, dict(H1, case_id='H1'))
    mod = s2_model(H1)
    res['model_check'] = {k: rel(mod.jet(x, y, idx), M[k]) for k, idx in (('H',()),('Jx',(0,)),('Jy',(1,)),('Hxx',(0,0)),('Hxy',(0,1)))}
    print('model vs collaborator matrices', res['model_check'])

    for name, p in (('H1', H1), ('H1_m1.0_Chern', CHERN), ('H1_m1.95', SMALLGAP)):
        mod = s2_model(p); N = 256
        x, y = grid(N); an = analytic_q1(x, y, p)
        P, dE, E, tE = run_exact(mod, N)
        g, Om, Q3 = objects_from_dP(P, dE, dE)
        exact = dict(gxx=g[(0,0)], gxy=g[(0,1)], dgxy=0.5*tr(dE[(0,0)]@dE[(1,)]+dE[(0,)]@dE[(0,1)]).real,
                     dygxx=tr(dE[(0,)]@dE[(0,1)]).real)
        Pf, dF, _, tF = run_fft(mod, N)
        fftv = dict(gxx=0.5*tr(dF[(0,)]@dF[(0,)]).real, gxy=0.5*tr(dF[(0,)]@dF[(1,)]).real,
                    dgxy=0.5*tr(dF[(0,0)]@dF[(1,)]+dF[(0,)]@dF[(0,1)]).real, dygxx=tr(dF[(0,)]@dF[(0,1)]).real)
        # FD as in Q1 (centered differences of P then of g)
        h = 2*np.pi/N; diff = lambda a, ax: (np.roll(a,-1,ax)-np.roll(a,1,ax))/(2*h)
        px, py = diff(P,0), diff(P,1); gxyfd = 0.5*tr(px@py).real; gxxfd = 0.5*tr(px@px).real
        fd = dict(gxx=gxxfd, gxy=gxyfd, dgxy=diff(gxyfd,0), dygxx=diff(gxxfd,1))
        # Chern number from exact Omega
        chern = float(np.sum(Om[(0,1)])*(2*np.pi/N)**2/(2*np.pi))
        r = dict(min_gap=float((E[...,1]-E[...,0]).min()), chern=chern, t_exact=tE, t_fft=tF,
                 exact={k: rel(exact[k], an[k]) for k in an if k!='gap'},
                 fft={k: rel(fftv[k], an[k]) for k in an if k!='gap'},
                 fd={k: rel(fd[k], an[k]) for k in an if k!='gap'},
                 fft_vs_exact_d3P=max(rel(dF[i], dE[i]) for i in IDX3),
                 fft_vs_exact_d2P=max(rel(dF[i], dE[i]) for i in IDX2))
        # FFT convergence of d3P vs exact for smaller N
        conv = {}
        for Nc in (32, 64, 128):
            mc = s2_model(p); Pc, dc, _, _ = run_exact(mc, Nc); _, fc, _, _ = run_fft(mc, Nc)
            conv[Nc] = max(rel(fc[i], dc[i]) for i in IDX3)
        r['fft_d3P_convergence'] = conv
        res[name] = r
        print(name, json.dumps(r, indent=1))

    # Stencil + accuracy at 64 random points, H1 and Chern
    for name, p in (('H1', H1), ('H1_m1.0_Chern', CHERN)):
        mod = s2_model(p); kp = rng.uniform(-np.pi, np.pi, size=(2, 64))
        _, dE, _ = exact_dP(mod, kp[0], kp[1], 0, IDX1+IDX2+IDX3)
        st = {}
        for idx in ((0,), (0,1), (0,0,1)):
            best = {}
            for order in (4, 8):
                for h in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3):
                    best[(order, h)] = rel(run_stencil(mod, kp, idx, h, order), dE[idx])
            st[str(idx)] = {f'o{o}_h{h:g}': v for (o, h), v in best.items()}
            # Richardson on order-4 stencil, h and h/2
            h = 2e-2; a = run_stencil(mod, kp, idx, h, 4); b = run_stencil(mod, kp, idx, h/2, 4)
            st[str(idx)]['richardson_o4_h0.02'] = rel((16*b-a)/15, dE[idx])
        res['stencil_'+name] = st
        print('stencil', name, json.dumps(st, indent=1))

    # Generality: 3- and 4-band random models, exact vs FFT, plus identities
    for nb in (2, 3, 4):
        mod = random_model(nb, 7+nb, 2.5); N = 128
        P, dE, E, tE = run_exact(mod, N)
        _, dF, _, tF = run_fft(mod, N)
        gaps = np.abs(E[..., 1:]-E[..., :1]).min()
        g, Om, Q3 = objects_from_dP(P, dE, dE)
        # Gamma check: Re Q3 vs Christoffel from FFT derivatives of exact g
        dg = {(c, a, b): fft_deriv(g[(a, b)], int(c == 0), int(c == 1), N).real for c in (0,1) for a in (0,1) for b in (0,1)}
        gam = max(rel(Q3[(a,i,j)].real, 0.5*(dg[(i,a,j)]+dg[(j,a,i)]-dg[(a,i,j)])) for a in (0,1) for i in (0,1) for j in (0,1))
        # Eq. (37): Im Q_{a,ij} - T_aij = -(1/6)(d_i Om_aj + d_j Om_ai); T = cyclic sym of ImQ
        imq = {k: v.imag for k, v in Q3.items()}
        T = {(a,i,j): (imq[(a,i,j)]+imq[(i,j,a)]+imq[(j,a,i)])/3 for a in (0,1) for i in (0,1) for j in (0,1)}
        # exact dOmega: d_i Om_aj = i Tr[d_iP [d_aP,d_jP] + P([d_iaP,d_jP]+[d_aP,d_ijP])]
        def d2(i, j): return dE[tuple(sorted((i, j)))]
        def dOm(i, a, j):
            com = lambda X, Y: X@Y-Y@X
            return (1j*tr(dE[(i,)]@com(dE[(a,)], dE[(j,)]) + P@(com(d2(i,a), dE[(j,)]) + com(dE[(a,)], d2(i,j))))).real
        eq37 = max(float(np.max(np.abs(imq[(a,i,j)]-T[(a,i,j)] + (dOm(i,a,j)+dOm(j,a,i))/6))) / float(np.max(np.abs(imq[(a,i,j)]))+1e-30)
                   for a in (0,1) for i in (0,1) for j in (0,1))
        # Gauge/basis invariance: random unitary basis change of H (k-independent) leaves traces invariant
        r = dict(nb=nb, min_gap_band0=float(gaps), t_exact=tE, t_fft=tF,
                 fft_vs_exact_d3P=max(rel(dF[i], dE[i]) for i in IDX3),
                 gamma_identity=gam, eq37_max_rel=eq37)
        res[f'random_{nb}band'] = r
        print(json.dumps(r, indent=1))
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else 'compare_methods_results.json', 'w'), indent=1, default=str)
