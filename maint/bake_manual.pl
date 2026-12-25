#!/usr/bin/perl

# Program to extract the text from UserGuide.org and bake it into
# a fortran routine so that the manual and parts of it can be displayed
# by optool.

$cmd = "/Applications/Emacs.app/Contents/MacOS/Emacs UserGuide.org --batch -f org-ascii-export-to-ascii --kill";
system($cmd);

$manual = do {
  local $/ = undef;
  open my $fh, "<", "UserGuide.txt" or die "could not open UserGuide.txt: $!";
  <$fh>;
};

@lines = split(/^/,$manual);
$manf90 = "subroutine manual(what)\n  character*(*) what\n  write(*,*)\n  if (what.eq.'all') then\n";
$inopt = 0;
foreach (@lines) {
  last if /^Footnotes/;
  if ($skip and /^$/) {
    $skip = 0;
    next;
  }
  if ($skip) {
    next;
  }
  if (/^[[]/) {
    $skip = 1;
    next;
  }
  if (/^\s*\\appendix\s*$/) {
    # The appendices start here.  The line itself is LaTeX, drop it.
    $appendix = 1;
    next;
  }
  if ($appendix and /^(\d+)((?:\.\d+)*) /) {
    # A heading in the appendices.  The text refers to them as
    # appendix A, B.1 etc, so replace the section number by a letter.
    $first = $1 unless defined $first;
    $letter = chr(ord("A") + $1 - $first);
    $shorter = length($1) - 1;
    s/^\d+/$letter/;
  } elsif ($shorter and /^[=~]+$/) {
    # The line under that heading, make it fit the shorter heading.
    substr($_,0,$shorter) = "";
    $shorter = 0;
  }
  if (/^ +`\[?-([a-zA-Z]+(?:[-_][a-zA-Z0-9]+)*)/) {
    # Start of an option
    $inopt = 1;
    if ($1 eq "a") {
      $manf90 .= "  endif\n  if((what.eq.'-a').or.(what.eq.'-amin').or.(what.eq.'-amax').or.(what.eq.'-apow').or.(what.eq.'-na').or.(what.eq.'all')&\n          .or.(what.eq.'-amean').or.(what.eq.'-asig')) then\n";
    } elsif ($1 eq "l") {
      $manf90 .= "  endif\n  if((what.eq.'-l').or.(what.eq.'-lmin').or.(what.eq.'-lmax').or.(what.eq.'-nl').or.(what.eq.'-nlam').or.(what.eq.'all')) then\n";
    } elsif ($1 =~ /^update-data/) {
      # -update-data and -update-data-force are shown together
      $manf90 .= "  endif\n  if((what.eq.'-update-data').or.(what.eq.'-update-data-force').or.(what.eq.'all')) then\n";
    } else {
      $manf90 .= "  endif\n  if((what.eq.'-$1').or.(what.eq.'all')) then\n";
    }
  }
  if ($inopt and /^\S/) {
    $inopt = 0;
    $manf90 .= "  endif\n  if(what.eq.'all') then\n";
  }
  if (/^\s+(\*?Example key\*?\s+)(\*?Material\*?\s+)(\*?Keys exist for\*?\s+)(\*?Reference)/) {
    # The table with the keys for the external lnk files starts here.
    # Remember where the columns are.
    $exttable = 1;
    @extpos = ($-[1],$-[2],$-[3],$-[4]);
  } elsif ($exttable and /^\s*$/) {
    $exttable = 0;
  }
  if ($exttable) {
    # A row of that table.  It is too wide, so write the key, the
    # material and the reference in one line, and what keys exist
    # as a paragraph below it.
    next if /^\s*-[- ]+$/;
    chomp;
    $_ .= " " x 400;
    @c = (substr($_,$extpos[0],$extpos[1]-$extpos[0]),
          substr($_,$extpos[1],$extpos[2]-$extpos[1]),
          substr($_,$extpos[2],$extpos[3]-$extpos[2]),
          substr($_,$extpos[3]));
    foreach $c (@c) {
      $c =~ s/[`'*]//g;
      $c =~ s/(?<=[A-Za-z])_\{?(\d)\}?/$1/g;   # H_{2}O, but not 20_1
      $c =~ s/^\s+|\s+$//g;
      $c =~ s/\s+/ /g;
    }
    $c[3] =~ s/^\[|\]$//g;
    $_ = sprintf("  %-32s %s (%s)",$c[0],$c[1],$c[3]);
    $line = "     ";
    foreach $w (split(/ /,$c[2])) {
      if (length($line)+length($w) > 72) {
        $_ .= "\n$line";
        $line = "     ";
      }
      $line .= " $w";
    }
    $_ .= "\n$line" if $line =~ /\S/;
  }
  elsif (length($_) >= 110 and /\\quad/) {
    # This is the size distribution table. Fix it for this purpose.
    $_=~ s/\\left//g;
    $_=~ s/\\right//g;
    $_=~ s/\{\\mathrm\{m\}\}/m/g;
    $_=~ s/\\sigma\b/sig/g;
    $_=~ s/\\exp/exp\b/g;
    $_=~ s/\\ln\b/ln/g;
    $_=~ s/\\propto\b/ ~/g;
    $_=~ s/\$//g;
    $_=~ s/\\quad\b/  /g;
    $_=~ s/\\frac\{1\}\{2\}/0.5/g;
    $_=~ s/|//g;
    $_=~ s/[ \t]+$//;
    $_=~ s/powerlaw     /powerlaw/;
  }
  elsif (length($_) >= 110 and (/mmf A0 DF/ or /^\s+-+\+-/ or /^\s+\$[fDk]/)) {
    # This is the MMF table.  Turn the LaTeX into plain text and
    # use fixed column widths.
    s/\\mathrm\{([^{}]*)\}/$1/g;
    s/\\sqrt\{([^{}]*)\}/sqrt($1)/g;
    s/\\(ln)\b/ $1/g;
    s/\\,/ /g;
    s/\$//g;
    s/\*//g;
    1 while s/_\{([^{}]*)\}/_$1/g;
    1 while s/\^\{([^{}]*)\}/^($1)/g;
    @c = map { s/^\s+|\s+$//g; s/\s+/ /g; $_ } split(/\|/);
    if (/^\s+-+\+-/) {
      $_ = "        " . ("-" x 6) . "+" . ("-" x 17) . "+" . ("-" x 19) . "+" . ("-" x 38);
    } else {
      $_ = sprintf("         %-5s| %-16s| %-18s| %s",@c);
    }
    $_ =~ s/[ \t]+$//;
  }
  elsif (length($_) >= 110) {
    # This is the material table, do special stuff to make it look ok.
    $a = substr($_,2,58);
    $b = substr($_,98,14);
    $b =~ s/\]\s*$//;
    $_ = "$a $b";
    s/\*/ /g;
    s/{//g;
    s/}/  /g;
    s/\\fbox/     /g;
  }
  s/\\fbox\{([^{}]*)\}/[$1]/g;   # a material key in running text
  s/\\hfill\{\}/     /g;
  s/\\underline\{ \}/_/g;
  chomp;
  s/'/ /g;
  s/`/ /g;
  next if ($last eq "") and ($_ eq "");
  $last = $_;
  s/\"/\"\"/g;     # a literal " in a Fortran format string
  foreach $l (length($_) ? split(/\n/) : ("")) {
    $manf90 .= "     write(*,'(\"$l\")')\n";
  }
}
$manf90 .= "  endif\nend subroutine manual\n";

print "$manf90";
