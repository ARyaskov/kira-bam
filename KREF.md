# KREF support

Build with Rust 1.100.1 or later and `cargo build --locked --features kref`
to use kira-reference 0.1.0 from crates.io. The default features are unchanged.

CRAM checks header lengths and M5 against the checksum-verified KREF
manifest by default. Requested sequence blocks are verified during reads.
Set `KIRA_BAM_KREF_VERIFY=full` to scan every sequence against its manifest
before processing CRAM, including blocks outside the requested interval.
Use full verification when auditing a stored reference for latent damage.
