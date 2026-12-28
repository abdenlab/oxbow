/**
 * One memory budget for several caches. Each cache (an "owner") reports
 * the entries it holds with `charge` and their use with `touch`. When the
 * total exceeds `maxBytes`, the budget evicts the least recently used
 * entries across all owners, calling `owner.evict(key)` for each. Bytes
 * reported with `pin` count toward the total but are never evicted; they
 * are for data every query needs, such as an index file.
 *
 * Every `RangeSource` and `Coordinator` uses `defaultBudget` unless given
 * another, so the caches of a page share one total.
 */
export class MemoryBudget {
  constructor({ maxBytes = 512 * 1024 * 1024 } = {}) {
    this.maxBytes = maxBytes;
    this.bytes = 0;
    /** Entries in least recently used order. @type {Map<string, {owner: any, key: any, bytes: number, pinned: boolean}>} */
    this.entries = new Map();
    /** A number per owner, for entry ids. */
    this.owners = new WeakMap();
    this.nextOwner = 0;
  }

  #id(owner, key) {
    let n = this.owners.get(owner);
    if (n === undefined) { n = this.nextOwner++; this.owners.set(owner, n); }
    return `${n}|${key}`;
  }

  #set(owner, key, bytes, pinned) {
    const id = this.#id(owner, key);
    const old = this.entries.get(id);
    if (old) { this.entries.delete(id); this.bytes -= old.bytes; }
    this.entries.set(id, { owner, key, bytes, pinned });
    this.bytes += bytes;
    return id;
  }

  /** Add or resize an evictable entry, then evict down to the cap; the entry itself is kept. */
  charge(owner, key, bytes) {
    this.#evict(this.#set(owner, key, bytes, false));
  }

  /** Add bytes that count toward the total but are never evicted. */
  pin(owner, key, bytes) {
    this.#evict(this.#set(owner, key, bytes, true));
  }

  /** Mark an entry as recently used. */
  touch(owner, key) {
    const id = this.#id(owner, key);
    const e = this.entries.get(id);
    if (e) { this.entries.delete(id); this.entries.set(id, e); }
  }

  /** Forget an entry its owner has dropped. */
  release(owner, key) {
    const id = this.#id(owner, key);
    const e = this.entries.get(id);
    if (e) { this.entries.delete(id); this.bytes -= e.bytes; }
  }

  #evict(keep) {
    for (const [id, e] of this.entries) {
      if (this.bytes <= this.maxBytes) return;
      if (e.pinned || id === keep) continue;
      this.entries.delete(id);
      this.bytes -= e.bytes;
      e.owner.evict(e.key);
    }
  }
}

export const defaultBudget = new MemoryBudget();
