# Local KREF support

The standalone Cargo manifest builds without a checkout of kira-reference.
For the optional KREF v1 adapter, use the integration manifest prepared by
`integrations/prepare.py` from the kira-reference repository. Run Cargo with
`--features kref` against that manifest. The integration build uses the Rust
minimum declared in `package.metadata.kref`.
