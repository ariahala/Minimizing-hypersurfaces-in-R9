# 1 January 2027 · OpenTimestamps

These receipts cover the [276-page manuscript and supplements](https://github.com/ariahala/Minimizing-hypersurfaces-in-R9/tree/2cf8f4afa45a568e8279f545f177de032db93e26) at revision `2cf8f4afa45a568e8279f545f177de032db93e26`. The [PDF](https://github.com/ariahala/Minimizing-hypersurfaces-in-R9/blob/2cf8f4afa45a568e8279f545f177de032db93e26/singular-set-R9.pdf), [LaTeX source](https://github.com/ariahala/Minimizing-hypersurfaces-in-R9/blob/2cf8f4afa45a568e8279f545f177de032db93e26/singular-set-R9.tex) and [manifest](SHA256SUMS) each have a detached receipt. The manifest covers both ZIP archives, including the integer witnesses, and the earlier timestamp records. It predates the creation of this directory.

At submission on 1 January 2027 UTC, three calendars returned pending attestations for each file. A pending receipt records calendar acceptance. Bitcoin confirmation requires a later upgrade and verification.

From the root of a checkout containing this directory and the corresponding manuscript, check the archived manifest and inspect the receipts with the OpenTimestamps client.

```sh
dir=timestamps/2027-01-01
shasum -a 256 -c "$dir/SHA256SUMS"
ots info "$dir/singular-set-R9.pdf.ots"
ots info "$dir/singular-set-R9.tex.ots"
ots info "$dir/SHA256SUMS.ots"
```

To check for confirmation without changing the original receipts, upgrade copies and verify against the exact release files.

```sh
copies=$(mktemp -d)
cp "$dir"/*.ots "$copies/"
ots upgrade "$copies"/*.ots
ots verify -f singular-set-R9.pdf "$copies/singular-set-R9.pdf.ots"
ots verify -f singular-set-R9.tex "$copies/singular-set-R9.tex.ots"
ots verify -f "$dir/SHA256SUMS" "$copies/SHA256SUMS.ots"
```

The [14 December receipts](../b7d7126/) belong to the earlier draft.
