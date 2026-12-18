#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use IO::Compress::Gzip qw($GzipError);

# Read an uncompressed, single-end Nanopore FASTQ stream on stdin. The caller
# decompresses all members of the CAT_FASTQ gzip with pipefail enabled.
my ($kit, $sample, $barcode, $report, $output);
GetOptions('kit=s' => \$kit, 'sample=s' => \$sample, 'barcode=s' => \$barcode,
           'report=s' => \$report, 'filtered-fastq=s' => \$output) or die "Invalid options\n";
die "Expected --kit, --sample and --report\n" unless $kit && defined($sample) && length($sample) && $report;

sub revcomp {
    my $seq = reverse $_[0];
    $seq =~ tr/ACGT/TGCA/;
    return $seq;
}

my ($assigned) = ($barcode // '') =~ /^(?:barcode|NB)0*([1-9]\d?)$/i;
undef $assigned if defined($assigned) && $assigned > 96;
open my $table, '<', $kit or die "$kit: $!";
readline $table;
my %motifs;
while (<$table>) {
    chomp;
    /^NB(\d\d)\t([ACGT]{24})$/ or die "Invalid Native V14 barcode entry: $_";
    my ($id, $core) = (int($1), $2);
    # Seven immediately adjacent bases shared by both native kit flank arrangements.
    my ($left, $right) = ('AGGTTAA', 'CAGCACC');
    $motifs{$core} = [$id, $left, $right];
    $motifs{revcomp($core)} = [$id, revcomp($right), revcomp($left)];
}
keys(%motifs) == 192 or die "Expected 96 distinct double-stranded barcodes\n";
my $alternatives = join('|', sort keys %motifs);
my $pattern = qr/(?:$alternatives)/;
my $margin = 200;
my ($total, $eligible, $internal, $discordant, $supported, $removed) = (0) x 6;
my $writer = defined($output) ? IO::Compress::Gzip->new($output, Level => 1) : undef;
die "Cannot open $output: $GzipError" if defined($output) && !$writer;

while (defined(my $header = <STDIN>)) {
    my $seq_line = <STDIN>;
    my $sep = <STDIN>;
    my $qual = <STDIN>;
    die "Invalid or truncated four-line FASTQ record " . ($total+1) . "\n"
        unless defined($qual) && $header =~ /^\@/ && $sep =~ /^\+/;
    my $seq = uc($seq_line);
    $seq =~ s/\r?\n\z//;
    my $quality_length = length($qual) - ($qual =~ /\r\n\z/ ? 2 : $qual =~ /\n\z/ ? 1 : 0);
    die "Sequence/quality length mismatch at record " . ($total+1) . "\n" unless length($seq) == $quality_length;
    ++$total;
    my ($found, $foreign, $flanked) = (0, 0, 0);
    if (length($seq) >= 2*$margin + 24) {
        ++$eligible;
        pos($seq) = $margin;
        while ($seq =~ /($pattern)/g) {
            my ($start, $end) = ($-[0], $+[0]);
            last if $end > length($seq) - $margin;
            my ($id, $left, $right) = @{$motifs{$1}};
            $found = 1;
            $foreign = 1 if defined($assigned) && $id != $assigned;
            $flanked = 1 if substr($seq, $start-length($left), length($left)) eq $left
                        && substr($seq, $end, length($right)) eq $right;
            pos($seq) = $start + 1;
        }
    }
    $internal += $found;
    $discordant += $foreign;
    $supported += $flanked;
    if ($writer) {
        if ($flanked) { ++$removed; }
        else { $writer->print($header, $seq_line, $sep, $qual) or die "$GzipError"; }
    }
}
if ($writer) {
    $writer->close() or die "$GzipError";
    unlink($output) or die "$output: $!" if $total == $removed;
}
open my $csv, '>', $report or die "$report: $!";
my @fields = qw(Mode Assigned Total_Reads Eligible_Reads Exact_Core_Reads Different_Core_Reads Flank_Supported_Reads Removed_Reads);
print $csv join(',', 'Sample', map { "Internal_Barcode_$_" } @fields), "\n";
sub csv_quote { my $v = shift; $v =~ s/"/""/g; return qq{"$v"}; }
print $csv join(',', csv_quote($sample), defined($output) ? 'filter' : 'audit', csv_quote($barcode // ''),
    $total, $eligible, $internal, defined($assigned) ? $discordant : 'NA',
    $supported, $removed), "\n";
close $csv or die "$report: $!";
