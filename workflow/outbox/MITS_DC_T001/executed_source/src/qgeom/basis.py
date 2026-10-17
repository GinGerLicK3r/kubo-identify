"""Manual energy-primitive times geometric/velocity-structure candidates."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class CandidateTerm:
    name: str
    energy: str
    structure: str
    gap_power: int = 0

class CandidateLibrary:
    def __init__(self,terms,E0=1.):
        self.terms=tuple(CandidateTerm(**t) if isinstance(t,dict) else t for t in terms)
        self.E0=E0
        if len({t.name for t in self.terms})!=len(self.terms):raise ValueError('Duplicate candidate names')

    @property
    def names(self):return [t.name for t in self.terms]

    def evaluate(self,primitives,structures,gap):
        columns=[]
        for term in self.terms:
            factor=self.E0**2 if term.structure.startswith('g') else 1.
            columns.append(primitives[term.energy]*factor*(gap/self.E0)**term.gap_power*structures[term.structure])
        return np.stack(columns,axis=-1)
