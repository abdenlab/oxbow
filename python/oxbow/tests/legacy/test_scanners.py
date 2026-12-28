import pickle

import pyarrow as pa
import pytest
import pytest_manifest

import oxbow._legacy._ext as ox
from .utils import Input


class TestPySamScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["qname", "rname", "mapq"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                pickle.loads(
                    pickle.dumps(ox.PySamScanner("data/sample.sam", fields="*"))
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["qname", "rname", "foo"])
        scanner = pickle.loads(
            pickle.dumps(
                pickle.loads(
                    pickle.dumps(ox.PySamScanner("data/sample.sam", fields="*"))
                )
            )
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(ox.PySamScanner("data/sample.sam", fields="*"))
        )
        assert isinstance(scanner, ox.PySamScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PySamScanner("data/sample.sam", fields="*")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(36, 123)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PySamScanner("data/sample.sam.gz", compressed=True, fields="*")
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((53, 0), (53, 87))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(3473408, 3473495)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()


class TestPyBamScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["qname", "rname", "mapq"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                pickle.loads(
                    pickle.dumps(ox.PyBamScanner("data/sample.bam", fields="*"))
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["qname", "rname", "foo"])
        scanner = pickle.loads(
            pickle.dumps(
                pickle.loads(
                    pickle.dumps(ox.PyBamScanner("data/sample.bam", fields="*"))
                )
            )
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(ox.PyBamScanner("data/sample.bam", fields="*"))
        )
        assert isinstance(scanner, ox.PyBamScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyBamScanner("data/sample.ubam", compressed=False, fields="*")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(130, 339)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PyBamScanner("data/sample.bam", fields="*")
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((643, 977), (643, 1693))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 3
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(42140625, 42141341)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()


class TestPyBcfScanner:
    def test_chrom_names(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_names()

    def test_chrom_sizes(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_sizes()

    def test_info_field_defs(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.info_field_defs()

    def test_genotype_field_defs(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.genotype_field_defs()

    def test_sample_names(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert 1233 == len(scanner.sample_names())

    @pytest.mark.parametrize(
        "input",
        Input.permute(batch_size=[2]),
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples=["HG00096", "HG00101", "HG00103"],
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["name", "sequence", "foo"])
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    @pytest.mark.parametrize(
        "input",
        Input.permute(
            region=["Y"],
            index=["data/sample.bcf.csi"],
            batch_size=[2],
        ),
    )
    def test_scan_query(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples=["HG00096", "HG00101", "HG00103"],
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan_query(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBcfScanner(
                    "data/sample.bcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert isinstance(scanner, ox.PyBcfScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyBcfScanner(
            "data/sample.ubcf",
            compressed=False,
            fields="*",
            info_fields="*",
            genotype_fields="*",
            samples="*",
        )
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(100242, 102922)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PyBcfScanner(
            "data/sample.bcf",
            fields="*",
            info_fields="*",
            genotype_fields="*",
            samples="*",
        )
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((4713, 1341), (7244, 436))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 48
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(308872509, 474743220)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()

    def _scan_batch(self, **kwargs):
        scanner = ox.PyBcfScanner("data/sample.bcf", fields="*", **kwargs)
        schema = scanner.schema()
        stream = scanner.scan()
        return pa.RecordBatchReader.from_stream(
            data=stream, schema=pa.schema(schema)
        ).read_next_batch()

    def test_info_omit_no_column(self):
        # info_fields=None → no "info" column
        batch = self._scan_batch(info_fields=None)
        assert "info" not in batch.schema.names

    def test_info_empty_select_empty_struct(self):
        # info_fields=[] → "info" column present as empty struct
        batch = self._scan_batch(info_fields=[])
        assert "info" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("info").type)
        assert batch.schema.field("info").type.num_fields == 0

    def test_genotype_omit_no_columns(self):
        # genotype_fields=None with samples → no genotype columns
        batch = self._scan_batch(
            genotype_fields=None,
            samples=["HG00096", "HG00101"],
        )
        assert "HG00096" not in batch.schema.names
        assert "HG00101" not in batch.schema.names
        assert "samples" not in batch.schema.names

    def test_genotype_empty_by_sample_empty_struct_columns(self):
        # genotype_fields=[] with samples, genotype_by="sample" → per-sample columns with empty struct
        batch = self._scan_batch(
            genotype_fields=[],
            genotype_by="sample",
            samples=["HG00096", "HG00101"],
        )
        assert "HG00096" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("HG00096").type)
        assert batch.schema.field("HG00096").type.num_fields == 0

    def test_genotype_empty_by_field_no_columns(self):
        # genotype_fields=[] with samples, genotype_by="field" → no genotype columns
        batch = self._scan_batch(
            genotype_fields=[],
            genotype_by="field",
            samples=["HG00096", "HG00101"],
        )
        assert "HG00096" not in batch.schema.names
        assert "GT" not in batch.schema.names

    def test_samples_empty_nested_empty_struct(self):
        # samples=[] with genotype_fields, samples_nested=True → "samples" column with empty struct
        batch = self._scan_batch(
            genotype_fields=["GT"],
            samples=[],
            samples_nested=True,
        )
        assert "samples" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("samples").type)
        assert batch.schema.field("samples").type.num_fields == 0

    def test_samples_omit_no_nested_column(self):
        # samples=None with genotype_fields, samples_nested=True → no "samples" column
        batch = self._scan_batch(
            genotype_fields=["GT"],
            samples=None,
            samples_nested=True,
        )
        assert "samples" not in batch.schema.names


class TestPyVcfScanner:
    def test_chrom_names(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_names()

    def test_chrom_names_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_names()

    def test_chrom_sizes(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_sizes()

    def test_chrom_sizes_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.chrom_sizes()

    def test_info_field_names(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.info_field_names()

    def test_info_field_names_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.info_field_names()

    def test_info_field_defs(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.info_field_defs()

    def test_info_field_defs_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.info_field_defs()

    def test_genotype_field_names(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.genotype_field_names()

    def test_genotype_field_names_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.genotype_field_names()

    def test_genotype_field_defs(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.genotype_field_defs()

    def test_genotype_field_defs_compressed(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert manifest == scanner.genotype_field_defs()

    def test_sample_names(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert 3 == len(scanner.sample_names())

    def test_sample_names_compressed(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert 3 == len(scanner.sample_names())

    @pytest.mark.parametrize(
        "input",
        Input.permute(batch_size=[2]),
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    compressed=False,
                    samples=["NA12878i", "NA12891", "NA12892"],
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        Input.permute(batch_size=[2]),
    )
    def test_scan_compressed(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    compressed=True,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples=["NA12878i", "NA12891", "NA12892"],
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["name", "sequence", "foo"])
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    @pytest.mark.parametrize(
        "input",
        Input.permute(
            region=["X"],
            index=["data/sample.vcf.gz.csi", "data/sample.vcf.gz.tbi"],
            batch_size=[2],
        ),
    )
    def test_scan_query(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf.gz",
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    compressed=True,
                    samples=["NA12878i", "NA12891", "NA12892"],
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan_query(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyVcfScanner(
                    "data/sample.vcf",
                    compressed=False,
                    fields="*",
                    info_fields="*",
                    genotype_fields="*",
                    samples="*",
                )
            )
        )
        assert isinstance(scanner, ox.PyVcfScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyVcfScanner(
            "data/sample.vcf",
            compressed=False,
            fields="*",
            info_fields="*",
            genotype_fields="*",
            samples="*",
        )
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(24785, 55935)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 23

    def test_scan_virtual_ranges(self):
        scanner = ox.PyVcfScanner(
            "data/sample.vcf.gz",
            compressed=True,
            fields="*",
            info_fields="*",
            genotype_fields="*",
            samples="*",
        )
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((6516, 2243), (6516, 4502))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(427034819, 427037078)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()

    def _scan_batch(self, **kwargs):
        scanner = ox.PyVcfScanner(
            "data/sample.vcf", compressed=False, fields="*", **kwargs
        )
        schema = scanner.schema()
        stream = scanner.scan()
        return pa.RecordBatchReader.from_stream(
            data=stream, schema=pa.schema(schema)
        ).read_next_batch()

    def test_info_omit_no_column(self):
        # info_fields=None → no "info" column
        batch = self._scan_batch(info_fields=None)
        assert "info" not in batch.schema.names

    def test_info_empty_select_empty_struct(self):
        # info_fields=[] → "info" column present as empty struct
        batch = self._scan_batch(info_fields=[])
        assert "info" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("info").type)
        assert batch.schema.field("info").type.num_fields == 0

    def test_genotype_omit_no_columns(self):
        # genotype_fields=None with samples → no genotype columns
        batch = self._scan_batch(
            genotype_fields=None,
            samples=["NA12878i", "NA12891"],
        )
        assert "NA12878i" not in batch.schema.names
        assert "NA12891" not in batch.schema.names
        assert "samples" not in batch.schema.names

    def test_genotype_empty_by_sample_empty_struct_columns(self):
        # genotype_fields=[] with samples, genotype_by="sample" → per-sample columns with empty struct
        batch = self._scan_batch(
            genotype_fields=[],
            genotype_by="sample",
            samples=["NA12878i", "NA12891"],
        )
        assert "NA12878i" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("NA12878i").type)
        assert batch.schema.field("NA12878i").type.num_fields == 0

    def test_genotype_empty_by_field_no_columns(self):
        # genotype_fields=[] with samples, genotype_by="field" → no genotype columns
        batch = self._scan_batch(
            genotype_fields=[],
            genotype_by="field",
            samples=["NA12878i", "NA12891"],
        )
        assert "NA12878i" not in batch.schema.names
        assert "GT" not in batch.schema.names

    def test_samples_empty_nested_empty_struct(self):
        # samples=[] with genotype_fields, samples_nested=True → "samples" column with empty struct
        batch = self._scan_batch(
            genotype_fields=["GT"],
            samples=[],
            samples_nested=True,
        )
        assert "samples" in batch.schema.names
        assert pa.types.is_struct(batch.schema.field("samples").type)
        assert batch.schema.field("samples").type.num_fields == 0

    def test_samples_omit_no_nested_column(self):
        # samples=None with genotype_fields, samples_nested=True → no "samples" column
        batch = self._scan_batch(
            genotype_fields=["GT"],
            samples=None,
            samples_nested=True,
        )
        assert "samples" not in batch.schema.names


class TestPyFastaScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["name", "sequence"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastaScanner("data/sample.fasta", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(regions=["seq1:10-20", "seq10"], index="data/sample.fasta.fai"),
            Input(
                regions=["seq1:10-20", "seq10", "seq2:1-30"],
                index="data/sample.fasta.fai",
            ),
        ],
    )
    def test_scan_query(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastaScanner("data/sample.fasta", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan_query(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["name", "sequence", "foo"])
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastaScanner("data/sample.fasta", fields="*"))
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastaScanner("data/sample.fasta", fields="*"))
        )
        assert isinstance(scanner, ox.PyFastaScanner)


class TestPyFastqScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["name", "sequence"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastqScanner("data/sample.fastq", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=["name", "sequence", "foo"])
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastqScanner("data/sample.fastq", fields="*"))
        )
        error = None
        try:
            scanner.scan(*input.args, **input.kwargs)
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(ox.PyFastqScanner("data/sample.fastq", fields="*"))
        )
        assert isinstance(scanner, ox.PyFastqScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyFastqScanner("data/sample.fastq", fields="*")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(90, 270)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PyFastqScanner(
            "data/sample.fastq.bgz", compressed=True, fields="*"
        )
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((37, 84), (37, 264))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2
        # # packed virtual positions
        stream = scanner.scan_virtual_ranges([(2424916, 2425096)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()


class TestPyBedScanner:
    @pytest.mark.parametrize(
        "input",
        [
            *Input.permute(batch_size=[1, 2, 3, 4], bed_schema=["bed3"]),
            *Input.permute(
                batch_size=[2],
                columns=[
                    None,
                    ("chrom", "start", "end"),
                ],
                bed_schema=[
                    "bed3",
                    "bed3+",
                    "bed3+3",
                    "bed3+6",
                    "bed6",
                    "bed6+",
                    "bed9",
                ],
            ),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        key = str(input)
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBedScanner(
                    "data/sample.bed",
                    bed_schema=input.kwargs.pop("bed_schema"),
                    fields="*",
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[key] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=("nonexistent-field",))
        error = None
        try:
            scanner = pickle.loads(
                pickle.dumps(ox.PyBedScanner("data/sample.bed", bed_schema="bed9"))
            )
            schema = scanner.schema()
            stream = scanner.scan(*input.args, **input.kwargs)
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            reader.read_next_batch().to_pydict()
        except ValueError as e:
            error = str(e)
        finally:
            assert manifest == error

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyBedScanner("data/sample.bed", bed_schema="bed9", fields="*")
            )
        )
        assert isinstance(scanner, ox.PyBedScanner)

    def test_project_rest(self):
        for bed_schema in ["bed6", "bed6+3", "bed9"]:
            scanner = ox.PyBedScanner(
                "data/sample.bed", bed_schema=bed_schema, fields="*"
            )
            schema = scanner.schema()
            assert "rest" not in [field.name for field in schema]

        scanner = ox.PyBedScanner("data/sample.bed", bed_schema="bed6+", fields="*")
        schema = scanner.schema()
        assert "rest" in [field.name for field in schema]

        reader = scanner.scan(columns=("start", "rest", "end"))
        batch = reader.read_next_batch()
        assert "rest" in batch.schema.names

    def test_scan_byte_ranges(self):
        scanner = ox.PyBedScanner("data/sample.bed", bed_schema="bed9", fields="*")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(108, 211)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PyBedScanner(
            "data/sample.bed.gz", bed_schema="bed9", compressed=True, fields="*"
        )
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((0, 162), (0, 468))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 6
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(162, 468)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()


class TestPyBigBedScanner:
    @pytest.mark.parametrize(
        "input",
        [
            *Input.permute(batch_size=[1, 2, 3, 4], bed_schema=["bed3"]),
            *Input.permute(
                batch_size=[2],
                columns=[
                    None,
                    ("chrom", "start", "end"),
                    ("chrom", "start", "end", "rest"),
                ],
                bed_schema=["bed3", "bed3+3", "bed3+6", "bed6", "bed9"],
            ),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        key = str(input)
        try:
            scanner = pickle.loads(
                pickle.dumps(
                    ox.PyBigBedScanner(
                        "data/sample.bb",
                        schema=input.kwargs.pop("bed_schema"),
                        fields="*",
                    )
                )
            )
            schema = scanner.schema()
            stream = scanner.scan(*input.args, **input.kwargs)
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            batch = reader.read_next_batch()
        except Exception as e:
            assert manifest[key] == str(e)
            pass
        else:
            assert manifest[key] == batch.to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=("chrom", "start", "end", "chromStarts"), batch_size=2),
        ],
    )
    def test_scan_with_autosql(self, input, manifest: pytest_manifest.Manifest):
        try:
            scanner = pickle.loads(
                pickle.dumps(
                    ox.PyBigBedScanner("data/autosql-sample.bb", schema="autosql")
                )
            )
            schema = scanner.schema()
            stream = scanner.scan(*input.args, **input.kwargs)
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            batch = reader.read_next_batch()
        except Exception as e:
            assert manifest[str(input)] == str(e)
            pass
        else:
            assert manifest[str(input)] == batch.to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=("nonexistent-field",))
        error = None
        try:
            scanner = pickle.loads(
                pickle.dumps(ox.PyBigBedScanner("data/sample.bb", fields="*"))
            )
            schema = scanner.schema()
            stream = scanner.scan(*input.args, **input.kwargs)
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            reader.read_next_batch().to_pydict()
        except ValueError as e:
            error = e
        finally:
            assert manifest == str(error)

    def test_pickle(self):
        scanner = pickle.loads(pickle.dumps(ox.PyBigBedScanner("data/sample.bb")))
        assert isinstance(scanner, ox.PyBigBedScanner)


class TestPyBigWigScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=("chrom", "start", "end"), batch_size=2),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyBigWigScanner("data/sample.bw", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    def test_scan_invalid_field(self, manifest):
        input = Input(columns=("nonexistent-field",))
        error = None
        try:
            scanner = pickle.loads(
                pickle.dumps(ox.PyBigWigScanner("data/sample.bw", fields="*"))
            )
            schema = scanner.schema()
            stream = scanner.scan(*input.args, **input.kwargs)
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            reader.read_next_batch().to_pydict()
        except ValueError as e:
            error = e
        finally:
            assert manifest == str(error)

    def test_pickle(self):
        scanner = pickle.loads(
            pickle.dumps(ox.PyBigWigScanner("data/sample.bw", fields="*"))
        )
        assert isinstance(scanner, ox.PyBigWigScanner)


class TestPyGffScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyGffScanner("data/sample.gff", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan_with_attributes(self, input, manifest: pytest_manifest.Manifest):
        attr_defs = ox.PyGffScanner("data/sample.gff").attribute_defs(1024)
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyGffScanner("data/sample.gff", fields="*", attribute_defs=attr_defs)
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan_sorted(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyGffScanner("data/sample.sorted.gff", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan_sorted_compressed(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyGffScanner(
                    "data/sample.sorted.gff.gz", fields="*", compressed=True
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            *Input.permute(
                batch_size=[1, 2, 3, 4],
                columns=[None, ["seqid", "start", "end"]],
                region=["chr1", "chr2"],
            ),
            Input(region="missing"),
        ],
    )
    def test_scan_query_sorted_compressed(
        self, input, manifest: pytest_manifest.Manifest
    ):
        try:
            scanner = pickle.loads(
                pickle.dumps(
                    ox.PyGffScanner(
                        "data/sample.sorted.gff.gz", fields="*", compressed=True
                    )
                )
            )
            schema = scanner.schema()
            stream = scanner.scan_query(
                *input.args,
                index="data/sample.sorted.gff.gz.tbi",
                **input.kwargs,
            )
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            result = reader.read_next_batch().to_pydict()
        except Exception as e:
            result = str(e)
            pass
        assert manifest[str(input)] == result

    def test_pickle(self):
        scanner = pickle.loads(pickle.dumps(ox.PyGffScanner("data/sample.gff")))
        assert isinstance(scanner, ox.PyGffScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyGffScanner("data/sample.gff")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(367, 1057)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 2

    def test_scan_virtual_ranges(self):
        scanner = ox.PyGffScanner("data/sample.sorted.gff.gz", compressed=True)
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((0, 859), (0, 2445))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 3
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(859, 2445)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()


class TestPyGtfScanner:
    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyGtfScanner("data/sample.gtf", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan_sorted(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyGtfScanner("data/sample.sorted.gtf", fields="*"))
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            Input(batch_size=1),
            Input(batch_size=2),
            Input(batch_size=3),
            Input(batch_size=4),
            Input(columns=["seqid", "start", "end"]),
        ],
    )
    def test_scan_sorted_compressed(self, input, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyGtfScanner(
                    "data/sample.sorted.gtf.gz", fields="*", compressed=True
                )
            )
        )
        schema = scanner.schema()
        stream = scanner.scan(*input.args, **input.kwargs)
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        assert manifest[str(input)] == reader.read_next_batch().to_pydict()

    @pytest.mark.parametrize(
        "input",
        [
            *Input.permute(
                batch_size=[1, 2, 3, 4],
                columns=[None, ["seqid", "start", "end"]],
                region=["chr1", "chr12"],
            ),
            Input(region="missing"),
        ],
    )
    def test_scan_query_sorted_compressed(
        self, input, manifest: pytest_manifest.Manifest
    ):
        try:
            scanner = pickle.loads(
                pickle.dumps(
                    ox.PyGtfScanner(
                        "data/sample.sorted.gtf.gz", fields="*", compressed=True
                    )
                )
            )
            schema = scanner.schema()
            stream = scanner.scan_query(
                *input.args,
                index="data/sample.sorted.gtf.gz.tbi",
                **input.kwargs,
            )
            reader = pa.RecordBatchReader.from_stream(
                data=stream, schema=pa.schema(schema)
            )
            result = reader.read_next_batch().to_pydict()
        except Exception as e:
            result = str(e)
            pass
        assert manifest[str(input)] == result

    def test_schema(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(ox.PyGtfScanner("data/sample.gtf", fields="*"))
        )
        schema = scanner.schema()
        assert manifest == schema.names

    def test_schema_with_fields(self, manifest: pytest_manifest.Manifest):
        scanner = pickle.loads(
            pickle.dumps(
                ox.PyGtfScanner("data/sample.gtf", fields=["seqid", "start", "end"])
            )
        )
        schema = scanner.schema()
        assert manifest == schema.names

    def test_pickle(self):
        scanner = pickle.loads(pickle.dumps(ox.PyGtfScanner("data/sample.gtf")))
        assert isinstance(scanner, ox.PyGtfScanner)

    def test_scan_byte_ranges(self):
        scanner = ox.PyGtfScanner("data/sample.gtf")
        schema = scanner.schema()
        stream = scanner.scan_byte_ranges([(475, 1771)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 3

    def test_scan_virtual_ranges(self):
        scanner = ox.PyGtfScanner("data/sample.sorted.gtf.gz", compressed=True)
        schema = scanner.schema()
        # unpacked virtual positions
        stream = scanner.scan_virtual_ranges([((0, 978), (0, 2376))])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch = reader.read_next_batch()
        assert batch.num_rows == 3
        # packed virtual positions
        stream = scanner.scan_virtual_ranges([(978, 2376)])
        reader = pa.RecordBatchReader.from_stream(data=stream, schema=pa.schema(schema))
        batch2 = reader.read_next_batch()
        assert batch.to_pydict() == batch2.to_pydict()
