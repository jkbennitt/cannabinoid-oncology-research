.PHONY: build test check check-no-comments verify-shards clean

build:
	cargo build --workspace

test:
	cargo test --workspace

check:
	cargo check --workspace --all-targets

check-no-comments:
	python3 scripts/check_no_comments.py

verify-shards:
	cargo run -p cannabis-onc-cli -- verify-manifest --manifest data/manifests/shards/example_shard.json

clean:
	cargo clean
