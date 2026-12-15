#!/bin/bash
# Build the boot jar from boot/src/main/java with Temurin 17 against the pinned
# Picard 3.5.0 jar. Usage: scripts/build_boot.sh [OUTPUT_DIR]   (default target/boot)
# Output: OUTPUT_DIR/rupicard-boot.jar, entries dated 2026-01-01T00:00:00Z so
# that the same sources give the same bytes.
set -euo pipefail
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
OUT="${1:-$ROOT/target/boot}"
PICARD_JAR="${PICARD_JAR:-$HOME/opt/picard-3.5.0/picard.jar}"
PICARD_SHA=b7d97861c3a54ba5a421f5a317f38382f955803862d30ef4aca2bcdc54943631
: "${JAVA_HOME:?source ~/opt/rugatk-env.sh first (Temurin 17)}"
JAVAC="$JAVA_HOME/bin/javac"
JAR="$JAVA_HOME/bin/jar"
ver="$("$JAVA_HOME/bin/java" -version 2>&1)"
case "$ver" in
  *Temurin-17.*) ;;
  *) echo "build_boot: JAVA_HOME is not Temurin 17: $ver" >&2; exit 1 ;;
esac
got="$(sha256sum "$PICARD_JAR" | cut -d' ' -f1)"
if [ "$got" != "$PICARD_SHA" ]; then
  echo "build_boot: $PICARD_JAR has sha256 $got, expected $PICARD_SHA" >&2
  exit 1
fi
SRC="$ROOT/boot/src/main/java"
mapfile -t files < <(cd "$SRC" && find . -name '*.java' -type f | LC_ALL=C sort)
if [ "${#files[@]}" -eq 0 ]; then
  echo "build_boot: no Java sources under $SRC" >&2
  exit 1
fi
rm -rf "$OUT/classes"
mkdir -p "$OUT/classes"
(cd "$SRC" && "$JAVAC" --release 17 -encoding UTF-8 -Xpkginfo:always -Werror -Xlint:all \
   -cp "$PICARD_JAR" -d "$OUT/classes" "${files[@]}")
rm -f "$OUT/rupicard-boot.jar"
"$JAR" --create --date=2026-01-01T00:00:00Z --file "$OUT/rupicard-boot.jar" -C "$OUT/classes" .
echo "build_boot: $OUT/rupicard-boot.jar ($(sha256sum "$OUT/rupicard-boot.jar" | cut -d' ' -f1))"
