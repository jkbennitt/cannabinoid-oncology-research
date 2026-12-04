.PHONY: build test check verify-shards clean

build:
	cargo build --workspace

test:
	cargo test --workspace

check:
	cargo check --workspace --all-targets

verify-shards:
	cargo run -p cannabis-onc-cli -- verify-manifest --manifest data/manifests/shards/example_shard.json

clean:
	cargo clean
