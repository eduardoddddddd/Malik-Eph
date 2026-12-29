#!/usr/bin/env bash
# Build MalikEph.xcframework (macOS arm64+x86_64, iOS arm64, iOS Simulator arm64+x86_64)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT_DIR="${1:-$ROOT/dist}"
HEADERS_DIR="$ROOT/crates/malik-eph-ffi/include"
LIB_NAME="libmalik_eph_ffi.a"

TARGETS=(
  "aarch64-apple-darwin"
  "x86_64-apple-darwin"
  "aarch64-apple-ios"
  "aarch64-apple-ios-sim"
  "x86_64-apple-ios"
)

echo "==> Ensuring Rust Apple targets are installed..."
rustup target add "${TARGETS[@]}"

echo "==> Building malik-eph-ffi (release) for all Apple targets..."
for target in "${TARGETS[@]}"; do
  echo "  -> $target"
  cargo build --manifest-path "$ROOT/Cargo.toml" -p malik-eph-ffi --release --target "$target"
done

BUILD_TMP="$OUT_DIR/.xcframework-staging"
rm -rf "$BUILD_TMP" "$OUT_DIR/MalikEph.xcframework"
mkdir -p "$BUILD_TMP/macos" "$BUILD_TMP/ios-sim"

echo "==> Creating universal fat static libraries (macOS & iOS Simulator)..."
lipo -create \
  "$ROOT/target/aarch64-apple-darwin/release/$LIB_NAME" \
  "$ROOT/target/x86_64-apple-darwin/release/$LIB_NAME" \
  -output "$BUILD_TMP/macos/$LIB_NAME"

lipo -create \
  "$ROOT/target/aarch64-apple-ios-sim/release/$LIB_NAME" \
  "$ROOT/target/x86_64-apple-ios/release/$LIB_NAME" \
  -output "$BUILD_TMP/ios-sim/$LIB_NAME"

echo "==> Assembling MalikEph.xcframework..."
xcodebuild -create-xcframework \
  -library "$BUILD_TMP/macos/$LIB_NAME" -headers "$HEADERS_DIR" \
  -library "$ROOT/target/aarch64-apple-ios/release/$LIB_NAME" -headers "$HEADERS_DIR" \
  -library "$BUILD_TMP/ios-sim/$LIB_NAME" -headers "$HEADERS_DIR" \
  -output "$OUT_DIR/MalikEph.xcframework"

rm -rf "$BUILD_TMP"
echo "==> Done: $OUT_DIR/MalikEph.xcframework"
