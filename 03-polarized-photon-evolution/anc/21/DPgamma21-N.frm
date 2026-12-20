* Polarized LUX photon row at (alpha_s/2pi)^2*(alpha/2pi), M scheme.
* Q2=e_j^2, SQ2=sum_i e_i^2, TF explicit, NF counts internal flavours.
* Quark column multiplies q_j+qbar_j. Moments are Mellin(P), not gamma.
* Odd N>=3, weak signed sums. den(u)=1/u. N=1 in first-moments.json.
L DPhACFCAN =
  + z3*(27*N^3/2 + 81*N^2/2 + 30*N + 6)*den(N)^2*den(N+1)^2*1
  + z3*(-12*N - 24)*den(N)*den(N+1)*S(R(1),N)
  + 1*(-3089*N^10/288 - 12661*N^9/288 - 10309*N^8/216 + 14125*N^7/432 + 89945*N^6/864 + 42665*N^5/864 - 2117*N^4/432 + 3143*N^3/216 + 73*N^2/4 - 29*N/3 - 6)*den(N-1)*den(N)^5*den(N+1)^5*1
  + 1*(N + 2)*den(N)*den(N+1)*S(R(-4),N)
  + 1*(2*N + 4)*den(N+1)*den(N)^2*S(R(-3),N)
  + 1*(2*N^5 + 6*N^4 + 5*N^3 + 4*N^2 + 9*N - 2)*den(N-1)*den(N)^2*den(N+1)^3*S(R(-2),N)
  + 1*(-6*N - 12)*den(N)*den(N+1)*S(R(-2,-2),N)
  + 1*(1753*N^5/108 + 3805*N^4/54 + 3893*N^3/36 + 4139*N^2/54 + 749*N/27 + 6)*den(N)^2*den(N+1)^4*S(R(1),N)
  + 1*(-4*N - 8)*den(N)*den(N+1)*S(R(1,-3),N)
  + 1*(-4*N - 8)*den(N)*den(N+1)^2*S(R(1,-2),N)
  + 1*(-367*N^2/36 - 115*N/4 - 301/18)*den(N)*den(N+1)^2*S(R(1,1),N)
  + 1*(11*N/6 + 11/3)*den(N)*den(N+1)*S(R(1,1,1),N)
  + 1*(2*N + 4)*den(N)*den(N+1)*S(R(1,1,2),N)
  + 1*(11*N^3/3 + 11*N^2 + 19*N/3 - 2)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(-2*N - 4)*den(N)*den(N+1)*S(R(1,2,1),N)
  + 1*(2*N + 4)*den(N)*den(N+1)*S(R(1,3),N)
  + 1*(-175*N^3/18 - 317*N^2/9 - 659*N/18 - 91/9)*den(N)*den(N+1)^3*S(R(2),N)
  + 1*(-2*N - 4)*den(N)*den(N+1)*S(R(2,-2),N)
  + 1*(N + 2)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(11*N^3/6 + 7*N^2/2 - 4*N/3 - 2)*den(N)^2*den(N+1)^2*S(R(3),N)
  + 1*(-N - 2)*den(N)*den(N+1)*S(R(4),N)
;
L DPhACFTFNFN =
  + 1*(241*N^7/72 + 965*N^6/72 + 3767*N^5/216 + 1013*N^4/216 - 853*N^3/108 + 25*N^2/54 + 7*N + 8/3)*den(N)^4*den(N+1)^4*1
  + 1*(-137*N^3/27 - 461*N^2/27 - 442*N/27 - 136/27)*den(N)*den(N+1)^3*S(R(1),N)
  + 1*(29*N^2/9 + 9*N + 46/9)*den(N)*den(N+1)^2*S(R(1,1),N)
  + 1*(-2*N/3 - 4/3)*den(N)*den(N+1)*S(R(1,1,1),N)
  + 1*(-4*N/3 - 8/3)*den(N)*den(N+1)*S(R(1,2),N)
  + 1*(28*N^2/9 + 8*N + 32/9)*den(N)*den(N+1)^2*S(R(2),N)
  + 1*(-2*N/3 - 4/3)*den(N)*den(N+1)*S(R(3),N)
;
L DPhACF2N =
  + z3*(-18*N - 36)*den(N)*den(N+1)*1
  + z3*(12*N + 24)*den(N)*den(N+1)*S(R(1),N)
  + 1*(115*N^10/32 + 383*N^9/32 - 89*N^8/8 - 1381*N^7/16 - 3001*N^6/32 + 471*N^5/32 + 441*N^4/16 - 267*N^3/8 - 169*N^2/4 + 9*N + 8)*den(N-1)*den(N)^5*den(N+1)^5*1
  + 1*(-2*N - 4)*den(N)*den(N+1)*S(R(-4),N)
  + 1*(-4*N - 8)*den(N+1)*den(N)^2*S(R(-3),N)
  + 1*(-4*N^5 - 12*N^4 - 10*N^3 - 8*N^2 - 18*N + 4)*den(N-1)*den(N)^2*den(N+1)^3*S(R(-2),N)
  + 1*(12*N + 24)*den(N)*den(N+1)*S(R(-2,-2),N)
  + 1*(9*N^7/4 + 37*N^6/2 + 199*N^5/4 + 57*N^4 + 14*N^3 - 77*N^2/2 - 28*N - 6)*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(8*N + 16)*den(N)*den(N+1)*S(R(1,-3),N)
  + 1*(8*N + 16)*den(N)*den(N+1)^2*S(R(1,-2),N)
  + 1*(-N^5/4 - 23*N^4/2 - 133*N^3/4 - 32*N^2 - 22*N - 6)*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(-15*N^3/2 - 33*N^2/2 - 2*N + 2)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(4*N + 8)*den(N)*den(N+1)*S(R(1,1,1,1),N)
  + 1*(2*N + 4)*den(N)*den(N+1)*S(R(1,1,2),N)
  + 1*(-6*N^2 - 16*N - 8)*den(N)*den(N+1)^2*S(R(1,2),N)
  + 1*(6*N + 12)*den(N)*den(N+1)*S(R(1,2,1),N)
  + 1*(-6*N - 12)*den(N)*den(N+1)*S(R(1,3),N)
  + 1*(12*N^3 + 48*N^2 + 58*N + 20)*den(N)*den(N+1)^3*S(R(2),N)
  + 1*(4*N + 8)*den(N)*den(N+1)*S(R(2,-2),N)
  + 1*(-3*N^3 - 7*N^2 - 4*N - 4)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(4*N + 8)*den(N)*den(N+1)*S(R(2,1,1),N)
  + 1*(-4*N - 8)*den(N)*den(N+1)*S(R(2,2),N)
  + 1*(9*N^3/2 + 27*N^2/2 + 10*N + 2)*den(N)^2*den(N+1)^2*S(R(3),N)
;
L DPhBCFTFN =
  + 1*(4*N^8 + 12*N^7 - 24*N^5 - 64*N^4 - 92*N^3 - 12*N^2 + 32*N + 16)*den(N-1)*den(N)^5*den(N+1)^5*1
  + 1*(-16)*den(N-1)*den(N)^2*den(N+1)^2*S(R(-2),N)
;
L DPhGCATFN =
  + z3*(-6*N^2 - 6*N - 12)*den(N)^2*den(N+1)^2*1
  + 1*(-4*N^10 - 16*N^9 + 2*N^8 + 40*N^7 - 39*N^6 - 65*N^5 - 85*N^4 - 279*N^3 - 54*N^2 + 76*N + 40)*den(N-1)*den(N+2)*den(N)^5*den(N+1)^5*1
  + 1*(-4)*den(N)*den(N+1)*S(R(-3),N)
  + 1*(4*N^5 + 8*N^4 - 20*N^3 - 24*N^2 - 16*N - 48)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^3*S(R(-2),N)
  + 1*(-N^6 + 2*N^5 - N^4 - 8*N^3 + 34*N^2 + 22*N + 4)*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(16)*den(N)^2*den(N+1)^2*S(R(1,-2),N)
  + 1*(4*N^4 - 12*N^2 + 12*N + 8)*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(-2*N^2 - 2*N + 4)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(2*N^2 + 2*N - 4)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(4*N + 8)*den(N)*den(N+1)^3*S(R(2),N)
  + 1*(-2*N^2 - 2*N + 4)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(2*N^2 + 2*N + 4)*den(N)^2*den(N+1)^2*S(R(3),N)
;
L DPhGCFTFN =
  + z3*(12*N^2 + 12*N + 24)*den(N)^2*den(N+1)^2*1
  + 1*(-10*N^10 - 49*N^9 - 48*N^8 + 81*N^7 + 227*N^6 + 300*N^5 + 255*N^4 + 28*N^3 - 48*N^2 + 16*N + 16)*den(N-1)*den(N+2)*den(N)^5*den(N+1)^5*1
  + 1*(16)*den(N)^2*den(N+1)^2*S(R(-3),N)
  + 1*(4*N^2 + 4*N + 40)*den(N-1)*den(N)*den(N+1)*den(N+2)*S(R(-2),N)
  + 1*(5*N^6 + 23*N^5 + 11*N^4 - 39*N^3 - 20*N^2 + 16*N + 8)*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(-32)*den(N)^2*den(N+1)^2*S(R(1,-2),N)
  + 1*(-3*N^4 - 6*N^3 + N^2 + 4*N + 4)*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(4*N^2 + 4*N - 8)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(-4*N^2 - 4*N + 8)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(6*N^3 + 4*N^2 - 22*N - 12)*den(N)^2*den(N+1)^3*S(R(2),N)
  + 1*(-2*N^2 - 2*N - 12)*den(N)^2*den(N+1)^2*S(R(3),N)
;
L DPgamq21N = Q2*CF*CA*DPhACFCAN + Q2*CF*TF*NF*DPhACFTFNFN + Q2*CF^2*DPhACF2N + SQ2*CF*TF*DPhBCFTFN;
L DPgamg21N = SQ2*CA*TF*DPhGCATFN + SQ2*CF*TF*DPhGCFTFN;
* Known photon field contribution from the electromagnetic beta function.
L DPgamgam21N = NC*SQ2*CF*(CF/4-133*CA/72+11*TF*NF/18);
