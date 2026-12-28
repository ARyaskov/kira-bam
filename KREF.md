# Local KREF support

The standalone Cargo manifest builds without a checkout of kira-reference.
For the optional KREF v1 adapter, use the integration manifest prepared by
`integrations/prepare.py` from the kira-reference repository. Run Cargo with
`--features kref` against that manifest. The integration build uses the Rust
minimum declared in `package.metadata.kref`.

CRAM checks header lengths and M5 against the checksum-verified KREF
manifest by default. Requested sequence blocks are verified during reads.
Set `KIRA_BAM_KREF_VERIFY=full` to scan every sequence against its manifest
before processing CRAM, including blocks outside the requested interval.
Use full verification when auditing a stored reference for latent damage.
