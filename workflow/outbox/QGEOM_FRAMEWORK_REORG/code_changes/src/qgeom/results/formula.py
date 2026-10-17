"""A numerical discovery result with explicit claim status and provenance."""
from dataclasses import dataclass,field
import numpy as np
from qgeom.discovery.smooth_coeff import ContinuousCoefficientModel
from qgeom.results.serialization import save_record,load_record
from qgeom.validation.provenance import jsonable

STATUSES={'coefficient_measured','functional_learned','symbolic_candidate','continuum_validated','analytically_verified'}
REQUIRED_PROVENANCE={'model_config_hash','observable_definition','observable_hash','structure_list','structure_hash',
    'spectral_coordinates','split_ids','tomography_hash','dependency_selection','learner_config','final_test_exposure'}


@dataclass
class FormulaResult:
    structures: list
    coefficient_functions: ContinuousCoefficientModel
    dependencies: dict
    validation_metrics: dict
    provenance: dict
    status: str = 'functional_learned'
    test_metrics: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.status not in STATUSES: raise ValueError('Unknown scientific status')
        if REQUIRED_PROVENANCE-set(self.provenance): raise ValueError('Incomplete scientific provenance')
        if len(self.structures)!=len(self.coefficient_functions.coefficient_names): raise ValueError('Channel count mismatch')
        if len(set(self.structures))!=len(self.structures): raise ValueError('Duplicate structural channel')
        actual={n:list(c['dependency']) for n,c in self.coefficient_functions.components.items()}
        if self.dependencies!=actual: raise ValueError('Dependency metadata differs from frozen functions')
        if self.status!='functional_learned':
            raise ValueError('A numerical spline result supports only functional_learned; other claims need separate evidence/types')

    def predict(self,spectral_coordinates,structure_matrix):
        design=np.asarray(structure_matrix)
        coefficients=self.coefficient_functions.predict(spectral_coordinates)
        if design.shape!=coefficients.shape or not np.isfinite(design).all(): raise ValueError('Invalid structural matrix')
        return np.sum(design*coefficients,axis=-1)

    def frozen_payload(self):
        provenance={k:v for k,v in self.provenance.items() if k!='final_test_exposure'}
        return jsonable(dict(structures=self.structures,model=self.coefficient_functions.to_dict(),dependencies=self.dependencies,
                             validation_metrics=self.validation_metrics,provenance=provenance,status=self.status))

    def to_dict(self):
        return dict(self.frozen_payload(),provenance=jsonable(self.provenance),test_metrics=jsonable(self.test_metrics))

    def save(self,path): save_record(path,'formula',self.to_dict())

    @classmethod
    def load(cls,path):
        value=load_record(path,'formula');value['coefficient_functions']=ContinuousCoefficientModel(**value.pop('model'))
        return cls(**value)
