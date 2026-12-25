"""Independent fair-netcdf-v1 writer. Uses validated reference artifacts only.

Invoke outside repeat measurement. The written file is reopened with netCDF4;
content, IDs, arity and fill are verified before lineage can be accepted.
"""
import argparse
import bisect
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # started by path, in the converter's own environment
from benchmarks.competitors.reference import element_line  # noqa: E402

REVISION = 'fair-netcdf-v1'
BLOCK = 65536  # rows per netCDF call; scalar calls dominated runtime


def _hash(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def _rows(reference, kind):
    path = Path(reference[kind + '_path'])
    if _hash(path) != reference['evidence_hashes'][kind]:
        raise ValueError('reference artifact hash mismatch')
    with path.open() as stream:
        for line in stream:
            yield line.split()


def _row_index(ids, node_id):
    position = bisect.bisect_left(ids, node_id)
    if position == len(ids) or ids[position] != node_id:
        raise ValueError('element references unknown node ID')
    return position


def convert(reference, reader, output, *, netcdf=None):
    """Write and independently reopen the declared D7 content contract."""
    if netcdf is None:
        import netCDF4 as netcdf
    if reader not in ('xarray', 'thalassa') or reference['verification_state'] != 'verified':
        raise ValueError('unsupported reader or incomplete reference')
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    nn, ne = reference['header_node_count'], reference['header_element_count']
    max_arity = max(int(row[1]) for row in _rows(reference, 'elements'))
    base = {'node_id': 'i8', 'x': 'f8', 'y': 'f8', 'depth': 'f8', 'element_id': 'i8', 'arity': 'i8'}
    if reader == 'xarray':
        dimensions, indexing, conn = {'node': nn, 'nele': ne, 'max_face_nodes': max_arity}, 'original-file-ids', 'connectivity'
    else:
        dimensions, indexing, conn = {'node': nn, 'nele': ne, 'nvertex': max_arity}, 'one-based-row-index', 'element'
    pad_dim = 'max_face_nodes' if reader == 'xarray' else 'nvertex'
    # fill_value 0 is the literal pad value; no _FillValue attribute is declared.
    contract = dict(revision=REVISION, dimensions=dimensions, variables={**base, conn: 'i8'}, fill_value=0,
                    indexing=indexing, ordering='ascending original IDs')
    dimension = 'nele'
    ids = []  # the single node-id array (ascending); row index = position
    with netcdf.Dataset(str(output), 'w', format='NETCDF4') as ds:
        for name, size in contract['dimensions'].items(): ds.createDimension(name, size)
        for name, dtype in contract['variables'].items():
            dims = ('node',) if name in ('node_id', 'x', 'y', 'depth') else (dimension, pad_dim) if name == conn else (dimension,)
            ds.createVariable(name, dtype, dims, fill_value=False)
        def flush_nodes(start, buf):
            if not buf: return
            stop = start + len(buf)
            for column, name in enumerate(('node_id', 'x', 'y', 'depth')):
                ds[name][start:stop] = [r[column] for r in buf]
        start, buf = 0, []
        for row in _rows(reference, 'nodes'):
            ids.append(int(row[0]))
            buf.append((int(row[0]), *map(float, row[1:])))
            if len(buf) == BLOCK: flush_nodes(start, buf); start += len(buf); buf = []
        flush_nodes(start, buf)

        def flush_elements(start, buf):
            if not buf: return
            stop = start + len(buf)
            ds['element_id'][start:stop] = [r[0] for r in buf]
            ds['arity'][start:stop] = [r[1] for r in buf]
            ds[conn][start:stop, :] = [r[2] for r in buf]
        start, buf = 0, []
        for row in _rows(reference, 'elements'):
            ident, arity, *nodes = map(int, row)
            if reader == 'thalassa':
                nodes = [_row_index(ids, v) + 1 for v in nodes]
            buf.append((ident, arity, nodes + [0] * (max_arity - arity)))
            if len(buf) == BLOCK: flush_elements(start, buf); start += len(buf); buf = []
        flush_elements(start, buf)
    hashes = {}
    # Stream verification so STOFS does not require another mesh-sized object.
    with netcdf.Dataset(str(output), 'r') as ds:
        ds.set_auto_mask(False)
        if len(ds.dimensions['node']) != nn or len(ds.dimensions[dimension]) != ne:
            raise ValueError('converted dimension mismatch')
        node_ids = ds['node_id'][:].tolist() if reader == 'thalassa' else None
        for name, expected_dtype in contract['variables'].items():
            if ds[name].dtype.kind != expected_dtype[0] or ds[name].dtype.itemsize != 8:
                raise ValueError('converted dtype mismatch')
        for kind, expected_count in (('nodes', nn), ('elements', ne)):
            digest, count = hashlib.sha256(), 0
            names = ('node_id', 'x', 'y', 'depth') if kind == 'nodes' else ('element_id', 'arity', conn)
            block = {}
            for index, source in enumerate(_rows(reference, kind)):
                offset = index % BLOCK
                if offset == 0:
                    block = {k: ds[k][index:index + BLOCK].tolist() for k in names}
                if kind == 'nodes':
                    row = [str(int(block['node_id'][offset])), *(repr(float(block[k][offset])) for k in ('x', 'y', 'depth'))]
                else:
                    arity = int(block['arity'][offset]); cells = block[conn][offset]
                    if arity not in (3, 4) or any(v != 0 for v in cells[arity:]):
                        raise ValueError('converted arity/fill mismatch')
                    cells = cells[:arity]
                    if node_ids is not None:
                        if any(v < 1 or v > len(node_ids) for v in cells):
                            raise ValueError('converted element index out of range')
                        cells = [node_ids[v - 1] for v in cells]
                    row = list(map(str, [int(block['element_id'][offset]), arity, *cells]))
                if row != source: raise ValueError('converted content/ID mapping mismatch')
                line = ' '.join(row)
                digest.update((('\n' if count else '') + (line if kind == 'nodes' else element_line(line))).encode()); count += 1
            if count != expected_count: raise ValueError('converted count mismatch')
            hashes['node_sha256' if kind == 'nodes' else 'element_sha256'] = digest.hexdigest()
    expected = {'node_sha256': reference['canonical_node_sha256'], 'element_sha256': reference['canonical_element_sha256']}
    if hashes != expected: raise ValueError('converted canonical hash mismatch')
    return dict(source_reference_id=reference['reference_id'], source_sha256=reference['raw_file_sha256'],
                converted_sha256=_hash(output), converted_path=str(output.resolve()), converted_format='NetCDF',
                reader=reader, contract=contract, converter_revision=REVISION,
                converter_sha256=_hash(__file__), netcdf4_version=netcdf.__version__,
                native_versions={'netcdf': netcdf.__netcdf4libversion__, 'hdf5': netcdf.__hdf5libversion__},
                source_to_row_maps={'nodes_path': reference['nodes_path'], 'elements_path': reference['elements_path'],
                                    'rule': 'row is ascending original ID rank', 'hashes': dict(reference['evidence_hashes'])},
                source_to_converted_id_map={'rule': 'identity original IDs' if reader == 'xarray' else 'one-based row index via node_id variable', 'independently_reopened': True},
                source_content_verification=dict(verification_state='verified', n_nodes=nn, n_elems=ne, **hashes))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--reference', required=True)
    parser.add_argument('--reader', required=True, choices=['xarray', 'thalassa'])
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    reference = json.loads(Path(args.reference).read_text())
    print(json.dumps(convert(reference, args.reader, args.output), allow_nan=False))


if __name__ == '__main__':
    main()
