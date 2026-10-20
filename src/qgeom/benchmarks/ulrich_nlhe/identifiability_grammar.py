"""The fixed T004 hypothesis grammar; no microscopic response coefficients."""
import numpy as np
from qgeom.observables.tensor_projection import project_quadratic_tensor

NAMES=('G1','G2','G3','G4[-]','G4[+]','G5[-]','G5[+]','G6[-]','G6[+]',
       'O1','O2','O3[-]','O3[+]','O4[-]','O4[+]','D1[-]','D1[+]','D2[-]','D2[+]')
FORMULAS={
    'G1':'partial_a g_bc','G2':'(partial_b g_ac+partial_c g_ab)/2','G3':'delta_bc sum_l partial_l g_al',
    'G4[n]':'v_a^n g_bc','G5[n]':'(v_b^n g_ac+v_c^n g_ab)/2','G6[n]':'delta_bc sum_l v_l^n g_al',
    'O1':'(partial_b Omega_ac+partial_c Omega_ab)/2','O2':'delta_bc sum_l partial_l Omega_al',
    'O3[n]':'(v_b^n Omega_ac+v_c^n Omega_ab)/2','O4[n]':'delta_bc sum_l v_l^n Omega_al',
    'D1[n]':'v_a^n h_bc^n','D2[n]':'(v_b^n h_ac^n+v_c^n h_ab^n)/2'}
# These follow from the specified tensor/index symmetries, before seeing rank.
ALGEBRAIC_RELATIONS=[('G2','G1',-.5),('G5[-]','G4[-]',-.5),('G5[+]','G4[+]',-.5),
    ('O2','O1',2/3),('O4[-]','O3[-]',2/3),('O4[+]','O3[+]',2/3),
    ('D2[-]','D1[-]',-.5),('D2[+]','D1[+]',-.5)]


def candidates(primitives, dg, domega):
    g=primitives['metric'][...,0,:,:];o=primitives['curvature'][...,0,:,:]
    v=primitives['velocities'];h=primitives['hessians'];shape=g.shape[:-2]
    columns={name:np.empty(shape+(2,2,2)) for name in NAMES}
    for a in range(2):
        for b in range(2):
            for c in range(2):
                key=(...,a,b,c);delta=float(b==c)
                columns['G1'][key]=dg[...,a,b,c]
                columns['G2'][key]=(dg[...,b,a,c]+dg[...,c,a,b])/2
                columns['G3'][key]=delta*sum(dg[...,l,a,l] for l in range(2))
                columns['O1'][key]=(domega[...,b,a,c]+domega[...,c,a,b])/2
                columns['O2'][key]=delta*sum(domega[...,l,a,l] for l in range(2))
                for n,tag in enumerate(('-', '+')):
                    columns[f'G4[{tag}]'][key]=v[...,n,a]*g[...,b,c]
                    columns[f'G5[{tag}]'][key]=(v[...,n,b]*g[...,a,c]+v[...,n,c]*g[...,a,b])/2
                    columns[f'G6[{tag}]'][key]=delta*sum(v[...,n,l]*g[...,a,l] for l in range(2))
                    columns[f'O3[{tag}]'][key]=(v[...,n,b]*o[...,a,c]+v[...,n,c]*o[...,a,b])/2
                    columns[f'O4[{tag}]'][key]=delta*sum(v[...,n,l]*o[...,a,l] for l in range(2))
                    columns[f'D1[{tag}]'][key]=v[...,n,a]*h[...,n,b,c]
                    columns[f'D2[{tag}]'][key]=(v[...,n,b]*h[...,n,a,c]+v[...,n,c]*h[...,n,a,b])/2
    raw=np.stack([columns[name] for name in NAMES],axis=-4)
    raw=(raw+raw.swapaxes(-1,-2))/2
    hall=project_quadratic_tensor(raw).hall
    return raw,hall,hall[...,1,0,0]


def ibp_field(primitives,dg,domega,prefactor,family):
    """Full vector field and separately expanded continuum product-rule tensor."""
    e=primitives['energies'];v=primitives['velocities'];g=primitives['metric'][...,0,:,:]
    o=primitives['curvature'][...,0,:,:];shape=e.shape[:-1]
    if prefactor=='gap':f=e[...,1]-e[...,0];df=v[...,1,:]-v[...,0,:]
    elif prefactor=='band_center':f=e.mean(axis=-1);df=v.mean(axis=-2)
    else:raise ValueError('Unknown smooth prefactor')
    tensor=o if family==2 else g;derivative=domega if family==2 else dg
    field=np.zeros(shape+(2,2,2,2));expanded=np.empty(shape+(2,2,2))
    for a in range(2):
        for b in range(2):
            for c in range(2):
                if family==0:
                    field[...,a,a,b,c]=f*tensor[...,b,c]
                    expanded[...,a,b,c]=f*derivative[...,a,b,c]+df[...,a]*tensor[...,b,c]
                else:
                    for l in range(2):
                        field[...,l,a,b,c]=.5*((l==b)*f*tensor[...,a,c]+(l==c)*f*tensor[...,a,b])
                    expanded[...,a,b,c]=.5*(f*(derivative[...,b,a,c]+derivative[...,c,a,b])+df[...,b]*tensor[...,a,c]+df[...,c]*tensor[...,a,b])
    return field,expanded
