"""Versioned JSON envelopes. No pickle or dynamic object imports."""
import json
from pathlib import Path
from qgeom.validation.provenance import jsonable


def save_record(path,kind,payload):
    Path(path).write_text(json.dumps(dict(schema_version=1,kind=kind,payload=jsonable(payload)),indent=2,allow_nan=False)+'\n',encoding='utf-8')


def load_record(path,kind):
    record=json.loads(Path(path).read_text(encoding='utf-8'))
    if record.get('schema_version')!=1 or record.get('kind')!=kind:
        raise ValueError('Unsupported result schema or kind')
    return record['payload']
