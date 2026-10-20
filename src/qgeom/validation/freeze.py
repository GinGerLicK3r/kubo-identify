"""Freeze identity before exposing raw final labels; no automatic acceptance."""
from dataclasses import dataclass, field
from qgeom.validation.provenance import content_hash


def require_frozen_record(path,expected_hash=None):
    """Validate a completed immutable record before opening a reserved stage."""
    import json
    from pathlib import Path
    path=Path(path)
    if not path.is_file(): raise PermissionError('Required freeze is absent: '+path.name)
    record=json.loads(path.read_text(encoding='utf-8'))
    if (record.get('schema_version')!=1 or record.get('kind')!='frozen_design' or
        content_hash(record['payload'])!=record['sha256'] or
        (expected_hash is not None and record['sha256']!=expected_hash)):
        raise PermissionError('Frozen record identity changed')
    return record['payload']


def freeze_record(path,payload):
    """Persist an immutable, content-hashed design/configuration before labels.

    Unlike VerificationFreeze, this does not assign final-test roles. Reusing an
    identical record is allowed; replacing a different frozen payload is not.
    """
    import json
    import os
    from pathlib import Path
    from qgeom.validation.provenance import jsonable
    path=Path(path);value=jsonable(payload);digest=content_hash(value)
    record=dict(schema_version=1,kind='frozen_design',sha256=digest,payload=value)
    if path.exists():
        old=json.loads(path.read_text(encoding='utf-8'))
        if old!=record: raise ValueError('Frozen design/configuration differs')
        return old
    with path.open('x',encoding='utf-8') as stream:
        stream.write(json.dumps(record,indent=2,allow_nan=False)+'\n')
        stream.flush();os.fsync(stream.fileno())
    return record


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
