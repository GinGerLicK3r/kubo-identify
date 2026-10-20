"""Static direct/transitive import boundaries, including package reexports."""
import ast
import importlib.util
from pathlib import Path


def import_graph(package_root):
    graph={}
    for path in sorted(Path(package_root).rglob('*.py')):
        relative=path.relative_to(package_root).with_suffix('')
        parts=['qgeom',*relative.parts]
        if parts[-1]=='__init__': parts.pop()
        module='.'.join(parts)
        package=module if path.name=='__init__.py' else module.rpartition('.')[0]
        imports=set()
        for node in ast.walk(ast.parse(path.read_text(encoding='utf-8'))):
            if isinstance(node,ast.Import): imports.update(a.name for a in node.names)
            elif isinstance(node,ast.ImportFrom):
                target=importlib.util.resolve_name('.'*node.level+(node.module or ''),package) if node.level else node.module
                if target:
                    imports.add(target)
                    imports.update(target+'.'+a.name for a in node.names)
            # Explicit compatibility aliases are literal, never computed plugins.
            elif isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='import_module':
                if node.args and isinstance(node.args[0],ast.Constant): imports.add(node.args[0].value)
        graph[module]=sorted(n for n in imports if n.startswith('qgeom'))
    return graph


def boundary_violations(graph):
    violations=[]
    generic=('qgeom.core','qgeom.observables','qgeom.geometry','qgeom.discovery','qgeom.validation','qgeom.results')
    raw=('qgeom.observables','qgeom.benchmarks.q1_two_band.observable','qgeom.benchmarks.q1_two_band.q1_kernel',
         'qgeom.benchmarks.mitscherling_dc.observable','qgeom.benchmarks.xiang_2024_ff.observable',
         'qgeom.benchmarks.optical_tensor.observable')
    structural=('qgeom.geometry','qgeom.benchmarks.q1_two_band.structures','qgeom.benchmarks.q1_two_band.q1_geometry',
                'qgeom.benchmarks.mitscherling_dc.structures','qgeom.benchmarks.xiang_2024_ff.structures',
                'qgeom.benchmarks.optical_tensor.structures')
    def beneath(name,roots): return any(name==r or name.startswith(r+'.') for r in roots)
    for start in graph:
        seen=set();pending=list(graph[start])
        while pending:
            node=pending.pop()
            if node in seen: continue
            seen.add(node);pending.extend(graph.get(node,()))
        for node in seen:
            if beneath(start,generic) and beneath(node,('qgeom.benchmarks',)):
                violations.append((start,node,'generic imports benchmark'))
            if beneath(start,raw) and beneath(node,('qgeom.geometry','qgeom.discovery','qgeom.benchmarks.q1_two_band.structures','qgeom.benchmarks.mitscherling_dc.structures','qgeom.benchmarks.xiang_2024_ff.structures','qgeom.benchmarks.optical_tensor.structures')):
                violations.append((start,node,'raw label imports structural/learning path'))
            if beneath(start,structural) and beneath(node,raw):
                violations.append((start,node,'structural path imports raw labels'))
    return violations
