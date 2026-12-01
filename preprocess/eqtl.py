"""GTEx V7 TSV and V11 Parquet to legacy five-column Peregrine eQTL output."""
import csv
import gzip
from pathlib import Path


def _row(variant, gene, pval, tissue):
    if not variant or not gene or pval is None:
        return None
    parts = str(variant).split('_')
    if len(parts) < 2:
        return None
    chrom = parts[0]
    if not chrom.startswith('chr'):
        chrom = 'chr' + chrom
    try:
        pos = int(parts[1])
    except ValueError:
        return None
    return f'{chrom}\t{pos}\t{pos}\t{variant}\t{gene}_{pval}_{tissue}\n'


def eqtl_to_bedlike(variant_gene_file, output_bed, tissue=None):
    source, dest = Path(variant_gene_file), Path(output_bed)
    tissue = tissue or source.name.split('.')[0]
    dest.parent.mkdir(parents=True, exist_ok=True)
    temp = dest.with_name(dest.name + '.partial')
    count = 0
    try:
        with temp.open('w') as out:
            if source.suffix == '.parquet':
                import pyarrow.parquet as pq
                pf = pq.ParquetFile(source)
                columns = {'variant_id', 'phenotype_id', 'pval_nominal'}
                if not columns.issubset(pf.schema_arrow.names):
                    raise ValueError(f'Missing V11 fields in {source}')
                for batch in pf.iter_batches(batch_size=50000, columns=['variant_id', 'phenotype_id', 'pval_nominal']):
                    d = batch.to_pydict()
                    for v, g, pv in zip(d['variant_id'], d['phenotype_id'], d['pval_nominal']):
                        row = _row(v, g, pv, tissue)
                        if row:
                            out.write(row)
                            count += 1
            else:
                opener = gzip.open if source.suffix == '.gz' else open
                with opener(source, 'rt') as inp:
                    reader = csv.DictReader(inp, delimiter='\t')
                    if not {'variant_id', 'gene_id', 'pval_nominal'}.issubset(reader.fieldnames or []):
                        raise ValueError(f'Missing V7 fields in {source}')
                    for d in reader:
                        row = _row(d['variant_id'], d['gene_id'], d['pval_nominal'], tissue)
                        if row:
                            out.write(row)
                            count += 1
        temp.replace(dest)
    finally:
        temp.unlink(missing_ok=True)
    print(f'Wrote {count} eQTL intervals to {dest}', flush=True)
    return dest
