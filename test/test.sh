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

@test "Missing input file" {
  run ! $exe --cpus 1
  [[ "$output" =~ "input sequence file" ]]
}

@test "Invalid --cpus" {
  run ! $exe --cpus -1 scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --cpus" ]]
}

@test "Invalid --outfmt" {
  run ! $exe --outfmt vcf scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --outfmt" ]]
}

@test "Invalid --minid" {
  run ! $exe --minid 101 scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --minid" ]]
}

@test "Invalid --flank" {
  run ! $exe --flank -10 scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --flank" ]]
}

@test "Flank padding extends regions symmetrically (--flank 1000)" {
  run -0 --separate-stderr $exe --cpus 0 scer_c8_easy1.fasta
  read -r bchr bstart bend bhits <<< "${lines[0]}"
  run -0 --separate-stderr $exe --cpus 0 --flank 1000 scer_c8_easy1.fasta
  read -r pchr pstart pend phits <<< "${lines[0]}"
  [[ "$pchr" == "$bchr" ]]
  [[ "$pstart" -eq $((bstart - 1000)) ]]
  [[ "$pend" -eq $((bend + 1000)) ]]
  [[ "$phits" -eq "$bhits" ]]
}

@test "High --mingenes filters out smaller clusters" {
  run -0 --separate-stderr $exe --cpus 0 --mingenes 1000 scer_c8_easy1.fasta
  [[ -z "$output" ]]
  [[ "$stderr" =~ "No phage hits found" ]]
}

@test "Run on FASTA (scer_c8_easy1.fasta) to stdout, logs to stderr" {
  run -0 --separate-stderr $exe --cpus 0 scer_c8_easy1.fasta
  [[ -n "$output" ]]
  [[ "${lines[0]}" =~ ^scer_c8_easy_1_prophage_NC001416 ]]
  [[ ! "$output" =~ "[phastaf]" ]]
  [[ "$stderr" =~ "[phastaf]" ]]
  [[ ! "$stderr" =~ "cannot remove path" ]]
}

@test "Output format GFF3 (--outfmt gff)" {
  run -0 --separate-stderr $exe --cpus 0 scer_c8_easy1.fasta
  bed_line="${lines[0]}"
  run -0 --separate-stderr $exe --cpus 0 --outfmt gff scer_c8_easy1.fasta
  [[ "${lines[0]}" == "##gff-version 3" ]]
  [[ ! "$output" =~ "[phastaf]" ]]
  [[ "$stderr" =~ "[phastaf]" ]]
  read -r bchr bstart bend bhits <<< "$bed_line"
  read -r gchr gsrc gtype gstart gend gscore gstrand gphase gattr <<< "${lines[1]}"
  [[ "$gchr" == "$bchr" ]]
  [[ "$gsrc" == "phastaf" ]]
  [[ "$gtype" == "prophage" ]]
  [[ "$gstart" -eq $((bstart + 1)) ]]
  [[ "$gend" -eq "$bend" ]]
  [[ "$gscore" == "$bhits" ]]
  [[ "$gattr" == "ID=phage_1;hits=$bhits" ]]
}

@test "Output format FASTA (--outfmt fasta)" {
  run -0 --separate-stderr $exe --cpus 0 scer_c8_easy1.fasta
  bed_line="${lines[0]}"
  run -0 --separate-stderr $exe --cpus 0 --outfmt fasta scer_c8_easy1.fasta
  [[ ! "$output" =~ "[phastaf]" ]]
  [[ "$stderr" =~ "[phastaf]" ]]
  read -r bchr bstart bend bhits <<< "$bed_line"
  [[ "${lines[0]}" == ">${bchr}:${bstart}-${bend}" ]]
  seq="${lines[1]}"
  [[ "${#seq}" -eq $((bend - bstart)) ]]
}

@test "No phage hits produces empty BED, header-only GFF3, and empty FASTA" {
  in="$BATS_TEST_TMPDIR/nophage.fna"
  printf ">nophage\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n" > "$in"

  run -0 --separate-stderr $exe --cpus 0 "$in"
  [[ -z "$output" ]]
  [[ "$stderr" =~ "No phage hits found" ]]

  run -0 --separate-stderr $exe --cpus 0 --outfmt gff "$in"
  [[ "$output" == "##gff-version 3" ]]

  run -0 --separate-stderr $exe --cpus 0 --outfmt fasta "$in"
  [[ -z "$output" ]]
}

@test "Fail cleanly when diamond fails (bad --db)" {
  run ! $exe --cpus 0 --db "$BATS_TEST_TMPDIR/missing.dmnd" scer_c8_easy1.fasta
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

@test "Run on FASTA (AE004092.2.fna)" {
  run -0 --separate-stderr $exe --cpus 0 AE004092.2.fna
  [[ "${lines[0]}" =~ ^AE004092\.2 ]]
  [[ ! "$output" =~ "[phastaf]" ]]
}

@test "Run on GenBank (AE004092.2.gbk)" {
  run -0 --separate-stderr $exe --cpus 0 AE004092.2.gbk
  [[ "${lines[0]}" =~ ^AE004092 ]]
  [[ ! "$output" =~ "[phastaf]" ]]
}
