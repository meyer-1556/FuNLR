# Public-sequence hybrid installation fixture

The canonical dataset, configuration, provenance and reuse terms are in
[src/funlr/data/public_sequences](../../src/funlr/data/public_sequences/README.md).
These same assets ship in the Python wheel; no separate copy is maintained here.

With FuNLR and its external tools installed, run from any directory:

```bash
funlr demo --dataset public-sequences --outdir public-sequence-demo
```

To inspect or run the source configuration, use the canonical location:

```bash
funlr validate --config src/funlr/data/public_sequences/config.yaml
funlr run --config src/funlr/data/public_sequences/config.yaml --outdir public-sequence-demo
```

Run the source commands from the repository root and choose a new output directory.
This constructed fixture tests installation and regression behavior; it is not a
biological benchmark or a substitute for production databases.
