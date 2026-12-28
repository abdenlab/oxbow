import { RangeSource } from "./ranges.js";

/**
 * Open the file `data` as `format` ("bam", "vcf", "gff3", "bigwig", ...)
 * through the core's open protocol: the core says which bytes and which
 * companions it needs, and this function fetches them. `companions` gives
 * each companion the format may ask for (`index`, `fai`, `gzi`) as a
 * RangeSource or a getRange function. A companion not given is not looked
 * for: in the browser a missing file cannot be told from a refused or
 * failed one, and each miss logs an error the page cannot suppress (crate
 * plan, decision 7). Resolves to the core's opened file, whose
 * `bam_table(options)` and the like make tables.
 * @param {any} wasm  the initialized module
 * @param {string} format
 * @param {RangeSource} src
 * @param {{index?: RangeSource|Function, fai?: RangeSource|Function, gzi?: RangeSource|Function}} [companions]
 * @param {{signal?: AbortSignal}} [opts]
 */
export async function openFile(wasm, format, src, companions = {}, { signal } = {}) {
  const sources = {};
  for (const [k, v] of Object.entries(companions)) {
    if (v != null) sources[k] = v instanceof RangeSource ? v : new RangeSource(v);
  }
  return drive(wasm.open_format(format, undefined), src, sources, signal, (o) => o.opened());
}

/**
 * Drive a follow-up opening (GFF directives, bbi zoom counts), which reads
 * only the main file, to its result.
 */
export function followUp(opening, src, { signal } = {}) {
  return drive(opening, src, {}, signal, (o) => o.result());
}

async function drive(opening, src, sources, signal, done) {
  try {
    for (;;) {
      const need = opening.step();
      if (need === null) return done(opening);
      await Promise.all(need.map(([object, start, end]) => answer(opening, src, sources, object, start, end, signal)));
      signal?.throwIfAborted();
    }
  } finally {
    opening.free();
  }
}

/** Fetch one request and report it. */
async function answer(opening, src, sources, object, start, end, signal) {
  if (object === "main") {
    // The source's blocks: a block shorter than the source's block size is
    // the file's last, so fewer bytes than asked is the file's end.
    const parts = await src.blocks(start, end, signal);
    let got = start;
    for (const { offset, bytes } of parts) {
      opening.add("main", offset, bytes);
      got = Math.max(got, offset + bytes.length);
    }
    if (got < end) opening.eof("main", got);
    return;
  }
  const companion = sources[object];
  if (!companion) {
    opening.absent(object, "not looked");
    return;
  }
  const bytes = await companion.all(signal);
  opening.add(object, 0, bytes);
  opening.size(object, bytes.length);
}
