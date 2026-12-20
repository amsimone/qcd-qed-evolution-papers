#-
Off Statistics;
#include harmpol.h
S Q1,Q2,CF,CA,TF,NC,NF,D33,E1,SQ2,ej,ek,shift;
#include DPgamq31-larin-x.frm
#include DPgamq31-M-known-x.frm
.sort
L flavour = DPgamq31MKnownx + SQ2*shift;
L other = DPgamq31MKnownx + SQ2*shift;
.sort
Skip;
NSkip flavour;
id Q1=ej;
id Q2=ej^2;
.sort
Skip;
NSkip other;
id Q1=ek;
id Q2=ek^2;
.sort
L diff = flavour-other-(ej^2-ek^2)*DPgamq31MAx-(ej-ek)*E1*D33/NC*DPh31Dqx;
L ps = 8*NF*DPgamq31Zps3Kernelx+SQ2*(2-x);
L checkB = DPgamq31MBKnownx - CF*TF^2*NF*DPh31BCFTF2NFx - CF*CA*TF*DPh31BCFCATFx - CF^2*TF*(DPh31BCF2TFx + dDPh31BCF2TFx);
Print diff ps checkB;
.end
