.PHONY: build test check check-no-comments check-rust-first-boundary verify-shards clean

build:
	cargo build --workspace

test:
	cargo test --workspace --locked

check:
	cargo check --workspace --all-targets

check-no-comments:
	cargo run --locked -p cannabis-onc-cli -- check-no-comments

check-rust-first-boundary:
	cargo run --locked -p cannabis-onc-cli -- check-rust-first-boundary

verify-shards:
	cargo run -p cannabis-onc-cli -- verify-manifest --manifest data/manifests/shards/example_shard.json

clean:
	cargo clean
