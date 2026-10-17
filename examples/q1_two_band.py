"""Run with PYTHONPATH=src; tiny independent raw-label/structure example."""
from qgeom.benchmarks.q1_two_band.run import smoke


if __name__=='__main__':
    data=smoke()
    print({'raw_labels':data.raw_labels.shape,'structures':data.structure_matrix.shape,
           'coordinates':list(data.spectral_coordinates),'claim':'API smoke only; no fit or discovery claim'})
