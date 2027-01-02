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
  [[ ! "$output" =~ "Using sort" ]]
}

@test "Relative database with spaces and apostrophe, quiet mode and summary" {
  cd "$BATS_TEST_TMPDIR"
  ln -s "$dir/../db/phastaf.dmnd" "user's db.dmnd"
  printf '>sample\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > sample.fa
  run -0 --separate-stderr "$exe" --quiet --db "user's db.dmnd" --json summary.json sample.fa
  [[ -z "$output" && "$stderr" != *'[phastaf]'* ]]
  perl -MJSON::PP -0777 -ne 'my $r=decode_json($_); die unless $r->{genome_bp} == 40 && $r->{regions} == 0 && $r->{database}{sha256} =~ /^[a-f0-9]{64}$/' summary.json
  run ! "$exe" --quiet --json summary.json sample.fa
  [[ "$output" == *"already exists"* ]]
}

@test "Database identity is reported without a genome" {
  run -0 --separate-stderr "$exe" --dbinfo
  [[ "$output" == *"78f32aa07fc89b0014398bf16b4911195d1f248b939fd00be18b37c76dde64a6"* ]]
}

@test "Quiet mode still reports a missing database" {
  run ! --separate-stderr "$exe" --quiet --dbinfo --db "$BATS_TEST_TMPDIR/missing"
  [[ -z "$output" && "$stderr" == *"Not a database file"* ]]
}

@test "Failed update preserves the old database" {
  db="$BATS_TEST_TMPDIR/current.dmnd"
  echo original > "$db"
  PHASTAF_DB_URL="file://$BATS_TEST_TMPDIR/missing" run ! "$exe" --updatedb --db "$db"
  [[ "$(cat "$db")" == original ]]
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

@test "Invalid --edge" {
  run ! $exe --edge -1 scer_c8_easy1.fasta
  [[ "$output" =~ "Invalid --edge" ]]
}

@test "Short phage-dominated contig rescued by Rule A even with --edge 0" {
  # 4.9 kb slice of prophage (6 distinct loci, < 8 mingenes, >50% of contig)
  short="$BATS_TEST_TMPDIR/short_phage.fna"
  perl -ne 'if(/^>/){next} chomp; $s.=$_; END{print ">short_phage\n", substr($s, 251600, 4900), "\n"}' scer_c8_easy1.fasta > "$short"
  run -0 --separate-stderr $exe --cpus 0 --mingenes 8 --edge 0 "$short"
  [[ -n "$output" ]]
  read -r chr start end hits <<< "${lines[0]}"
  [[ "$chr" == "short_phage" ]]
  [[ "$hits" -ge 4 && "$hits" -lt 8 ]]
}

@test "Truncated prophage at contig edge rescued by --edge and dropped with --edge 0" {
  # 16 kb non-phage + 4.9 kb prophage at right end (20.9 kb total; <50% of contig, 6 hits near edge)
  edge_fna="$BATS_TEST_TMPDIR/edge_phage.fna"
  perl -ne 'if(/^>/){next} chomp; $s.=$_; END{print ">edge_phage\n", substr($s, 230000, 16000), substr($s, 251600, 4900), "\n"}' scer_c8_easy1.fasta > "$edge_fna"
  run -0 --separate-stderr $exe --cpus 0 --mingenes 8 --edge 1000 "$edge_fna"
  [[ -n "$output" ]]
  read -r chr start end hits <<< "${lines[0]}"
  [[ "$chr" == "edge_phage" ]]
  [[ "$hits" -ge 5 && "$hits" -lt 8 ]]

  run -0 --separate-stderr $exe --cpus 0 --mingenes 8 --edge 0 "$edge_fna"
  [[ -z "$output" ]]
  [[ "$stderr" =~ "No phage hits found" ]]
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
  [[ "$stderr" =~ "Masked 1 phage region totalling" ]]
  [[ "$stderr" =~ "% of genome)" ]]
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
  [[ "$gsrc" =~ ^phastaf:[0-9]+\.[0-9]+\.[0-9]+$ ]]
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
  run -0 --separate-stderr "$exe" --dbinfo --db "$newdb"
  [[ "$output" == *'"source":"custom"'* && "$output" == *updated_utc* ]]
  echo changed >> "$newdb"
  run -0 --separate-stderr "$exe" --dbinfo --db "$newdb"
  [[ "$output" == *'"source":"unknown"'* ]]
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

@test "Combine multiple input files" {
  run -0 --separate-stderr $exe --cpus 0 scer_c8_easy1.fasta AE004092.2.fna
  [[ "$output" =~ "scer_c8_easy_1_prophage_NC001416" ]]
  [[ "$output" =~ "AE004092.2" ]]
}

@test "Fail cleanly on duplicate sequence IDs across inputs" {
  run ! $exe --cpus 0 scer_c8_easy1.fasta scer_c8_easy1.fasta
  [[ "$output" =~ "Duplicate sequence ID" ]]
}
