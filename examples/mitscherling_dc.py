"""Sixteen local labels, not a Brillouin-zone integration or research rerun."""
from qgeom.benchmarks.mitscherling_dc.run import smoke


if __name__=='__main__':
    data,result=smoke()
    print({'accepted':result.accepted,'coefficients':result.coefficients.tolist(),'checks':result.checks})
