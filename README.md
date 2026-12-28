# oxbow <a href="https://github.com/abdenlab/oxbow"><img align="right" src="./docs/_static/logo.svg" height="38"></img></a>
[![DOI](https://zenodo.org/badge/641466193.svg)](https://zenodo.org/doi/10.5281/zenodo.10573864)
[![Docs](https://readthedocs.org/projects/cooler/badge/?version=latest)](https://app.readthedocs.org/projects/oxbow/)

Oxbow is a genomic data I/O library that models and translates next-generation sequencing (NGS) file formats into Apache [Arrow](https://arrow.apache.org/) representations, opening up genomic data to a richer ecosystem of computational tools. 

For example, through oxbow you can access conventional NGS files as in-memory or larger-than-memory data frames in Python, R, and more. Check out the [quickstart guide](https://oxbow.readthedocs.io/en/latest/getting-started/quickstart.html) to see how it works.

Read the [documentation](https://oxbow.readthedocs.io/).

The project is a monorepo:

1. [**Rust**](https://crates.io/crates/oxbow) (`crates/`) - The `oxbow` library reads regions, partitions and whole files as streams of Arrow batches, and does no I/O of its own. `oxbow-kernels` aggregates Arrow tables over genomic bins. `oxbow-datafusion` is an experimental table provider for DataFusion.
2. [**Python**](https://pypi.org/project/oxbow/) (`python/oxbow/`) - One class per format, and the kernels.
3. **JavaScript** (`js/`) - The library compiled to WebAssembly, for reading remote files in the browser.
4. **R** (`r/`) - Minimal bindings, under development.

> [!NOTE]
> Version 0.9 has a new engine and a new Python API (`ox.BamFile` and the other classes). The functions of 0.8 (`ox.from_bam`, `ox.read_bam` and the others) still work, with a warning, and will be removed in 1.0. The 0.8 engine is in `legacy/`. See the [migration guide](docs/user-guide/migrating.md).

Learn more from our 
[blog post](https://open.substack.com/pub/lifeinbytes/p/breaking-out-of-bioinformatic-data-silos?utm_campaign=post&utm_medium=web).

## Contributing

Want to contribute? See the [contributing guide](https://oxbow.readthedocs.io/en/latest/contributing-guide/).
