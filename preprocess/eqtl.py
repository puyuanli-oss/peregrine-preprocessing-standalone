"""GTEx V7/V11 eQTL conversion to the original Peregrine format."""

from pathlib import Path
import gzip
import csv


def _format_record(variant_id, gene_id, pval, tissue):
    """Preserve the original five-column Peregrine output."""
    parts = str(variant_id).split("_")

    if len(parts) < 2:
        return None

    chrom = parts[0]
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom

    try:
        pos = int(parts[1])
    except ValueError:
        return None

    return (
        f"{chrom}\t{pos}\t{pos}\t{variant_id}\t"
        f"{gene_id}_{pval}_{tissue}\n"
    )


def eqtl_to_bedlike(variant_gene_file, output_bed, tissue=None):
    variant_gene_file = Path(variant_gene_file)
    output_bed = Path(output_bed)
    output_bed.parent.mkdir(parents=True, exist_ok=True)

    if tissue is None:
        tissue = variant_gene_file.name.split(".")[0]

    count = 0

    with open(output_bed, "w") as out:

        if variant_gene_file.suffix == ".parquet":
            import pyarrow.parquet as pq

            pf = pq.ParquetFile(variant_gene_file)

            required = {
                "variant_id", "phenotype_id", "pval_nominal"
            }

            if not required.issubset(
                set(pf.schema_arrow.names)
            ):
                raise ValueError(
                    f"Missing V11 columns in {variant_gene_file}"
                )

            for batch in pf.iter_batches(
                batch_size=50000,
                columns=[
                    "variant_id",
                    "phenotype_id",
                    "pval_nominal"
                ]
            ):
                data = batch.to_pydict()

                for vid, gid, pval in zip(
                    data["variant_id"],
                    data["phenotype_id"],
                    data["pval_nominal"]
                ):
                    if vid is None or gid is None or pval is None:
                        continue

                    row = _format_record(
                        vid, gid, pval, tissue
                    )

                    if row:
                        out.write(row)
                        count += 1

        else:
            opener = (
                gzip.open
                if variant_gene_file.suffix == ".gz"
                else open
            )

            with opener(variant_gene_file, "rt") as f:
                reader = csv.DictReader(f, delimiter="\t")

                required = {
                    "variant_id", "gene_id", "pval_nominal"
                }

                if not required.issubset(
                    set(reader.fieldnames or [])
                ):
                    raise ValueError(
                        f"Missing V7 columns in {variant_gene_file}"
                    )

                for record in reader:
                    row = _format_record(
                        record["variant_id"],
                        record["gene_id"],
                        record["pval_nominal"],
                        tissue
                    )

                    if row:
                        out.write(row)
                        count += 1

    print(f"Wrote {count} eQTL intervals to {output_bed}")
    return output_bed
