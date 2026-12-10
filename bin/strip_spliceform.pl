#!/usr/bin/env perl

use strict;
use warnings;
no warnings qw(experimental::vlb);

# In multicolumn input in which the first column is a transcript ID (mRNA or protein) with splice variant,
# return the data with the splice variant string stripped from the first column.
# Intended use: in tabular "gene family assignment" data derived from BLAST, mmseqs2, or hmmsearch,
# produce a gene ID in the first column.
# The regex below should handle geneID.1, geneID.m1, geneID.mRNA1, geneID-T1

while (<>){
  my @F = split(/\t/, $_);
  if ($. == 1 && $F[0] =~ /^#/){ print join ("\t",@F) } # print header
  else {
    if ( $F[0] =~ /(.+)\.\w\d+$/ ||
         $F[0] =~ /(.+\w\w+)\.\d{1,2}\.\d{1,2}$/ ||
         $F[0] =~ /(.+)(?<!LG\d{1,8}$|scaffold\d{1,8})\.\d+$/ ||
         $F[0] =~ /(.+)-T\d+$/ ||
         $F[0] =~ /(.+)(?<!ann\d)\.mRNA\d{1,8}$/ ||
         $F[0] =~ /^([^.]+\.[^.]+\.[^.]+\.[^.]+\.[^.]+)$/ ){
           $F[0]=$1; print join("\t",@F)
         }
    else { $F[0]="XX"; print join ("\t",@F) } # print a flag; this data will need special handling
  }
}

