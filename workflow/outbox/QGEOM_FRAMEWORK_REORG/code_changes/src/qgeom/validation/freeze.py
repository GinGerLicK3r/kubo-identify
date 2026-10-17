"""Freeze identity before exposing raw final labels; no automatic acceptance."""
from dataclasses import dataclass, field
from qgeom.validation.provenance import content_hash


@dataclass
class VerificationFreeze:
    model_hash: str
    permitted_model_ids: tuple
    previously_exposed_ids: tuple = ()
    exposure_events: list = field(default_factory=list)

    @classmethod
    def create(cls,result,model_ids,previously_exposed_ids=()):
        ids=tuple(model_ids)
        if not ids or len(ids)!=len(set(ids)): raise ValueError('Require unique final model IDs')
        if set(ids)&set(previously_exposed_ids): raise ValueError('Final model is already exposed')
        return cls(content_hash(result.frozen_payload()),ids,tuple(previously_exposed_ids))

    def expose(self,result,model_id):
        if content_hash(result.frozen_payload())!=self.model_hash: raise ValueError('Result changed after freeze')
        if model_id not in self.permitted_model_ids or model_id in self.exposure_events:
            raise ValueError('Unreserved or already exposed model')
        self.exposure_events.append(model_id)
