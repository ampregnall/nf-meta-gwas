# Static typing

**Decision (issue #22): adopt static typing gradually, using records.** Every module is now typed. `main.nf` isn't yet.

- `main.nf` uses `record(...)` for `meta`. It's still an old-style (untyped) workflow.
- Write new modules with types.
- Declare `meta` as a record with the fields the module uses, not as a `Map`.
- Convert `main.nf` last, as its own project. See the limits below.

`modules/prepare_vep_input.nf` is the example.

## Why records

We made the same mistakes in three versions of `PREPARE_VEP_INPUT`, using stub runs on Nextflow 26.10.7:

| Mistake | Old style | Typed, `meta: Map` | Typed, `meta` as a record |
|---|---|---|---|
| Misspelled `meta` field | Not caught | Not caught | **Caught by lint** |
| `meta` is missing a field | Not caught | Not caught | **Run fails** |
| Two files match a one-file output | Not caught | **Run fails** | **Run fails** |
| Extra tuple element, null file, or missing output | Run fails | Run fails | Run fails |

Types with a `Map` add little. With records, lint catches misspelled fields, so CI does too. `nextflow run` only warns about those type errors, so always run lint.

## What to expect

- **Old and typed modules work together.** A typed module can be used from the old-style `main.nf`, including its named outputs (`.out.name`).
- **Maps and records match.** Maps and records with the same values are equal, and match in `join` and `groupTuple`.
- **Switching `meta` to records didn't rerun anything.** All 209 stub tasks were reused.
- **Converting a module reruns its tasks, and then the tasks that use their results.** Converting `PREPARE_VEP_INPUT` reran 10 of the 209 stub tasks: 3 of its own and 7 after it. Don't convert `MUNGE_SUMSTATS` or other early modules unless they need to rerun anyway.
- **You may see `expected a Record but got a Map` when resuming.** Tasks saved before the switch still return a `Map`. The stub run still worked, and a clean run had no warnings.

## Converting a module

1. Add `nextflow.enable.types = true` at the top. Every process in the file must then be typed.
2. Add a record with only the `meta` fields the module uses. Extra fields are allowed.
3. Use `file()` for outputs with exactly one file, and `files()` for more. Run the real script to check how many files it makes, because stubs can't show that.
4. For a list of files, use `List<Path>`. Don't use `Iterable<Path>` inside a tuple: the files aren't staged, and there's no warning. Put them in the command with `files.collect { f -> "${f}" }.join(' ')`. Plain `files.join(' ')` doesn't escape special characters in file names, which can leave out a file without an error. `tests/stub/check_joins.sh` checks for this.
5. An optional output always emits, even with no files: callers get `[meta, []]`. The old style emitted nothing. Check that they can handle an empty list.
6. Keep output names the same, so `main.nf` doesn't need to change.
7. Set memory with a `mem_*` label, not in the module, and run `tests/lsf/check_lsf.sh`. If lint says a directive's closure isn't needed, remove it, unless it uses `task`.
8. Run lint and every script in `tests/stub/`. Compare the old and new outputs from the real script.

## Limits

- `main.nf` isn't typed, so lint doesn't catch swapped channels of the same type there, and neither do the stub or module tests. For example, they don't notice if two of the inputs joined for FLAMES are swapped. Check these by hand.
- For the same reason, lint doesn't catch misspelled `meta` fields there. It would be a bigger job: it has many `join` and `groupTuple` calls. The Nextflow docs recommend `groupBy` instead of `groupTuple`, and say that `join` on records doesn't support `failOnMismatch`. The report joins use that option to catch missing data, so they would need a replacement check first (see issue #28).
- Modules still read `params` directly. This works, but Nextflow recommends passing the values as process inputs. That changes task cache keys, so do it when a change will rerun the module anyway.
