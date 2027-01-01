#!/usr/bin/env bats

setup() {
  name="phastaf"
  bats_require_minimum_version 1.5.0
  dir=$(dirname "$BATS_TEST_FILENAME")
  cd "$dir"
  bin="$dir/../bin/$name"
  exe="$bin"
}

@test "Script syntax check" {
  run -0 perl -c "$bin"
}

@test "Version" {
  run -0 $exe --version
  [[ "${lines[0]}" =~ "$name" ]]
}

@test "Help" {
  run -0 $exe --help
  [[ "$output" =~ "USAGE" ]]
}

@test "Check dependencies" {
  run -0 $exe --check
  [[ "$output" =~ "Using any2fasta" ]]
  [[ "$output" =~ "Using bedtools" ]]
  [[ "$output" =~ "Using diamond" ]]
  [[ "$output" =~ "Using sort" ]]
}

@test "No parameters" {
  run ! $exe
}

@test "Bad option" {
  run ! $exe --nonexistent
  [[ "$output" =~ "Unknown option" ]]
}

@test "Missing --outdir" {
  run ! $exe scer_c8_easy1.fasta
  [[ "$output" =~ "--outdir" ]]
}

@test "Invalid --cpus" {
  run ! $exe --outdir "$BATS_TEST_TMPDIR/out" --cpus -1 scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --cpus" ]]
}

@test "Existing --outdir without --force" {
  out="$BATS_TEST_TMPDIR/existing"
  mkdir -p "$out"
  run ! $exe --outdir "$out" scer_c8_easy1.fasta
  [[ "$output" =~ "--force" ]]
}

@test "Run on FASTA (scer_c8_easy1.fasta)" {
  out="$BATS_TEST_TMPDIR/easy1"
  run -0 $exe --cpus 0 --outdir "$out" scer_c8_easy1.fasta
  [[ -s "$out/phage.bed" ]]
  [[ -s "$out/phastaf.log" ]]
  grep -q "^scer_c8_easy_1_prophage_NC001416" "$out/phage.bed"
}

@test "Overwrite existing --outdir with --force" {
  out="$BATS_TEST_TMPDIR/forced"
  mkdir -p "$out"
  run -0 $exe --force --cpus 0 --outdir "$out" scer_c8_easy1.fasta
  [[ "$output" =~ "Forced overwrite" ]]
  [[ -s "$out/phage.bed" ]]
}

@test "Run on FASTA (AE004092.2.fna)" {
  out="$BATS_TEST_TMPDIR/ae004092_fna"
  run -0 $exe --cpus 0 --outdir "$out" AE004092.2.fna
  [[ -s "$out/phage.bed" ]]
  grep -q "^AE004092.2" "$out/phage.bed"
}

@test "Run on GenBank (AE004092.2.gbk)" {
  out="$BATS_TEST_TMPDIR/ae004092_gbk"
  run -0 $exe --cpus 0 --outdir "$out" AE004092.2.gbk
  [[ -s "$out/phage.bed" ]]
  grep -q "^AE004092" "$out/phage.bed"
}

@test "No phage hits produces empty phage.bed" {
  in="$BATS_TEST_TMPDIR/nophage.fna"
  out="$BATS_TEST_TMPDIR/nophage_out"
  printf ">nophage\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n" > "$in"
  run -0 $exe --cpus 0 --outdir "$out" "$in"
  [[ "$output" =~ "No phage hits found" ]]
  [[ -f "$out/phage.bed" ]]
  [[ ! -s "$out/phage.bed" ]]
}

@test "Fail cleanly when diamond fails (bad --db)" {
  out="$BATS_TEST_TMPDIR/baddb_out"
  run ! $exe --cpus 0 --db "$BATS_TEST_TMPDIR/missing.dmnd" --outdir "$out" scer_c8_easy1.fasta
  [[ "$output" =~ "Error" ]]
}

@test "Update database with --updatedb" {
  faa="$BATS_TEST_TMPDIR/mock_phage.faa"
  newdb="$BATS_TEST_TMPDIR/custom_db/phastaf.dmnd"
  printf ">phage_prot_1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE\n" > "$faa"
  PHASTAF_DB_URL="file://$faa" run -0 $exe --updatedb --cpus 1 --db "$newdb"
  [[ "$output" =~ "Updated database" ]]
  [[ -s "$newdb" ]]
}
