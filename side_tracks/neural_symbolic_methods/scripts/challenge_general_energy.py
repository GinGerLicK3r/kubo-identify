"""Predeclared out-of-transferred-factor challenge; new spectra, no parameter changes."""
import benchmark_general_energy as b
b.CASES=[('unseen_quartic_gap',1/b.S**4)]
original=b.spectra
b.spectra=lambda n,seed,test=False:original(n,seed+170000,test)
if __name__=='__main__':b.main()
