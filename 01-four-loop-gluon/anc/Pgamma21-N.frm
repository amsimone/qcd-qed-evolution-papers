* O(alpha alpha_s^2) photon row of the mixed QCD x QED splitting matrix, from the LUX identity.
* P = sum (alpha_s/2pi)^m (alpha/2pi)^n P^(m,n); this file: P^(2,1).  P, not gamma = -Mellin(P).
* Quark column = coefficient of q_j + qbar_j (P_gamma qj = P_gamma qbarj, no factor 2).
* T_F explicit; NF = number of flavours in internal loops; Q2 = e_j^2, SQ2 = sum_i e_i^2.
* Sector A = e_j^2 part of P_gamma qj, B = sum e_i^2 part of P_gamma qj, G = sum e_i^2 part of P_gamma g.
* z3 = Zeta(3).  Source: 4loop-dglap/scripts/photon_row_alln.py; report reports/lux-photon-row-xspace-v1.
*
* Mellin-N, even-N branch: S(R(...),N) are harmonic sums (summer/harmpol notation) evaluated without
* (-1)^N factors; valid for even N >= 2 (N = 2 by continuation of removable poles).
* den(a) = 1/a.

L PACFCAN =
  + z3*(27*N^4/2 + 27*N^3 + 51*N^2/2 + 12*N + 18)*den(N-1)*den(N)^2*den(N+1)^2*1
  + z3*(-12*N^2 - 12*N - 24)*den(N-1)*den(N)*den(N+1)*S(R(1),N)
  + 1*(-4481*N^8/288 - 3587*N^7/72 - 8789*N^6/108 - 2879*N^5/48 - 35033*N^4/864 - 4147*N^3/432 + 3601*N^2/216 - 17*N/12 - 22/3)*den(N-1)*den(N)^4*den(N+1)^4*1
  + 1*(N^2 + N + 2)*den(N-1)*den(N)*den(N+1)*S(R(-4),N)
  + 1*(-2*N^4 - 2*N^3 - 12*N^2 - 8*N + 8)*den(N-1)*den(N)^2*den(N+1)^2*S(R(-3),N)
  + 1*(2*N^6 + 6*N^5 + 11*N^4 + 16*N^3 + 19*N^2 + 18*N + 16)*den(N-1)*den(N)^3*den(N+1)^3*S(R(-2),N)
  + 1*(-6*N^2 - 6*N - 12)*den(N-1)*den(N)*den(N+1)*S(R(-2,-2),N)
  + 1*(1427*N^6/54 + 10063*N^5/108 + 22109*N^4/108 + 31081*N^3/108 + 21673*N^2/108 + 1157*N/27 - 6)*den(N-1)*den(N)^2*den(N+1)^4*S(R(1),N)
  + 1*(-4*N^2 - 4*N - 8)*den(N-1)*den(N)*den(N+1)*S(R(1,-3),N)
  + 1*(4*N^3 + 28*N - 8)*den(N-1)*den(N+1)*den(N)^2*S(R(1,-2),N)
  + 1*(-433*N^3/36 - 200*N^2/9 - 455*N/12 - 433/18)*den(N-1)*den(N)*den(N+1)^2*S(R(1,1),N)
  + 1*(11*N^2/6 + 11*N/6 + 11/3)*den(N-1)*den(N)*den(N+1)*S(R(1,1,1),N)
  + 1*(2*N^2 + 2*N + 4)*den(N-1)*den(N)*den(N+1)*S(R(1,1,2),N)
  + 1*(11*N^4/3 + 22*N^3/3 + 10*N^2 + 19*N/3 - 2)*den(N-1)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(-2*N^2 - 2*N - 4)*den(N-1)*den(N)*den(N+1)*S(R(1,2,1),N)
  + 1*(2*N^2 + 2*N + 4)*den(N-1)*den(N)*den(N+1)*S(R(1,3),N)
  + 1*(-241*N^4/18 - 73*N^3/2 - 1187*N^2/18 - 1253*N/18 - 223/9)*den(N-1)*den(N)*den(N+1)^3*S(R(2),N)
  + 1*(-2*N^2 - 2*N - 4)*den(N-1)*den(N)*den(N+1)*S(R(2,-2),N)
  + 1*(N^2 + N + 2)*den(N-1)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(23*N^4/6 + 17*N^3/3 + 37*N^2/2 + 38*N/3 - 6)*den(N-1)*den(N)^2*den(N+1)^2*S(R(3),N)
  + 1*(-N^2 - N - 2)*den(N-1)*den(N)*den(N+1)*S(R(4),N)
  ;

L PACFTFNFN =
  + 1*(361*N^8/72 + 283*N^7/18 + 688*N^6/27 + 235*N^5/12 + 2929*N^4/216 + 335*N^3/108 - 179*N^2/54 + 7*N/3 + 8/3)*den(N-1)*den(N)^4*den(N+1)^4*1
  + 1*(-224*N^4/27 - 21*N^3 - 1138*N^2/27 - 1207*N/27 - 448/27)*den(N-1)*den(N)*den(N+1)^3*S(R(1),N)
  + 1*(35*N^3/9 + 64*N^2/9 + 37*N/3 + 70/9)*den(N-1)*den(N)*den(N+1)^2*S(R(1,1),N)
  + 1*(-2*N^2/3 - 2*N/3 - 4/3)*den(N-1)*den(N)*den(N+1)*S(R(1,1,1),N)
  + 1*(-4*N^2/3 - 4*N/3 - 8/3)*den(N-1)*den(N)*den(N+1)*S(R(1,2),N)
  + 1*(40*N^3/9 + 68*N^2/9 + 44*N/3 + 80/9)*den(N-1)*den(N)*den(N+1)^2*S(R(2),N)
  + 1*(-2*N^2/3 - 2*N/3 - 4/3)*den(N-1)*den(N)*den(N+1)*S(R(3),N)
  ;

L PACF2N =
  + z3*(-18*N^4 - 36*N^3 - 18*N^2 - 24)*den(N-1)*den(N)^2*den(N+1)^2*1
  + z3*(12*N^2 + 12*N + 24)*den(N-1)*den(N)*den(N+1)*S(R(1),N)
  + 1*(211*N^10/32 + 791*N^9/32 + 175*N^8/8 - 805*N^7/16 - 4081*N^6/32 - 3961*N^5/32 - 859*N^4/16 + 107*N^3/8 + 155*N^2/4 + 22*N + 4)*den(N-1)*den(N)^5*den(N+1)^5*1
  + 1*(-2*N^2 - 2*N - 4)*den(N-1)*den(N)*den(N+1)*S(R(-4),N)
  + 1*(4*N^4 + 4*N^3 + 24*N^2 + 16*N - 16)*den(N-1)*den(N)^2*den(N+1)^2*S(R(-3),N)
  + 1*(-4*N^6 - 12*N^5 - 22*N^4 - 32*N^3 - 38*N^2 - 36*N - 32)*den(N-1)*den(N)^3*den(N+1)^3*S(R(-2),N)
  + 1*(12*N^2 + 12*N + 24)*den(N-1)*den(N)*den(N+1)*S(R(-2,-2),N)
  + 1*(-9*N^8/2 - 25*N^7/4 - 95*N^6/4 - 161*N^5/4 - 29*N^4/4 + 123*N^3/2 + 65*N^2/2 - 10*N - 6)*den(N-1)*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(8*N^2 + 8*N + 16)*den(N-1)*den(N)*den(N+1)*S(R(1,-3),N)
  + 1*(-8*N^3 - 56*N + 16)*den(N-1)*den(N+1)*den(N)^2*S(R(1,-2),N)
  + 1*(29*N^6/4 + 29*N^5/4 + 83*N^4/4 + 11*N^3/4 - 22*N^2 - 22*N - 6)*den(N-1)*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(-27*N^4/2 - 21*N^3 - 91*N^2/2 - 26*N + 2)*den(N-1)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(4*N^2 + 4*N + 8)*den(N-1)*den(N)*den(N+1)*S(R(1,1,1,1),N)
  + 1*(2*N^2 + 2*N + 4)*den(N-1)*den(N)*den(N+1)*S(R(1,1,2),N)
  + 1*(-8*N^3 - 14*N^2 - 26*N - 16)*den(N-1)*den(N)*den(N+1)^2*S(R(1,2),N)
  + 1*(6*N^2 + 6*N + 12)*den(N-1)*den(N)*den(N+1)*S(R(1,2,1),N)
  + 1*(-6*N^2 - 6*N - 12)*den(N-1)*den(N)*den(N+1)*S(R(1,3),N)
  + 1*(12*N^5 + 38*N^4 + 60*N^3 + 64*N^2 + 34*N + 8)*den(N-1)*den(N)^2*den(N+1)^3*S(R(2),N)
  + 1*(4*N^2 + 4*N + 8)*den(N-1)*den(N)*den(N+1)*S(R(2,-2),N)
  + 1*(-5*N^4 - 8*N^3 - 19*N^2 - 12*N - 4)*den(N-1)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(4*N^2 + 4*N + 8)*den(N-1)*den(N)*den(N+1)*S(R(2,1,1),N)
  + 1*(-4*N^2 - 4*N - 8)*den(N-1)*den(N)*den(N+1)*S(R(2,2),N)
  + 1*(9*N^4/2 + 9*N^3 + 5*N^2/2 - 2*N + 10)*den(N-1)*den(N)^2*den(N+1)^2*S(R(3),N)
  ;

L PBCFTFN =
  + 1*(N^12 + 5*N^11 - 8*N^10 - 116*N^9 - 301*N^8 - 293*N^7 + 316*N^6 + 1620*N^5 + 2440*N^4 + 1968*N^3 + 1216*N^2 + 576*N + 128)*den(N-1)^2*den(N+2)^3*den(N)^5*den(N+1)^5*1
  + 1*(16*N^2 + 16*N + 32)*den(N+2)*den(N-1)^2*den(N)^2*den(N+1)^2*S(R(-2),N)
  ;

L PGCATFN =
  + z3*(-6*N^2 - 6*N - 12)*den(N)^2*den(N+1)^2*1
  + 1*(-6*N^14 - 56*N^13 - 228*N^12 - 556*N^11 - 945*N^10 - 1220*N^9 - 878*N^8 + 792*N^7 + 3457*N^6 + 5936*N^5 + 6680*N^4 + 5120*N^3 + 3024*N^2 + 1280*N + 256)*den(N-1)^2*den(N+2)^4*den(N)^5*den(N+1)^5*1
  + 1*(-4*N^2 - 4*N - 8)*den(N-1)*den(N)*den(N+1)*den(N+2)*S(R(-3),N)
  + 1*(8*N^7 + 28*N^6 + 28*N^5 - 20*N^4 + 28*N^3 + 152*N^2 + 96*N + 64)*den(N-1)^2*den(N)^2*den(N+2)^2*den(N+1)^3*S(R(-2),N)
  + 1*(-N^10 + N^9 + 37*N^8 + 189*N^7 + 362*N^6 + 174*N^5 - 122*N^4 - 64*N^3 - 80*N^2 - 96*N - 32)*den(N-1)*den(N+2)^3*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(-16*N^2 - 16*N - 32)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,-2),N)
  + 1*(8*N^7 + 32*N^6 + 44*N^5 - 12*N^4 - 72*N^3 - 32*N^2 - 48*N - 32)*den(N-1)*den(N+2)^2*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(-2*N^4 - 4*N^3 - 10*N^2 - 8*N - 8)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(2*N^4 + 4*N^3 + 10*N^2 + 8*N + 8)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(4*N^4 + 8*N^3 + 8*N^2 + 4*N - 8)*den(N-1)*den(N)*den(N+2)^2*den(N+1)^3*S(R(2),N)
  + 1*(-2*N^4 - 4*N^3 - 10*N^2 - 8*N - 8)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(2,1),N)
  + 1*(2*N^2 + 2*N + 4)*den(N)^2*den(N+1)^2*S(R(3),N)
  ;

L PGCFTFN =
  + z3*(12*N^2 + 12*N + 24)*den(N)^2*den(N+1)^2*1
  + 1*(-21*N^10/2 - 109*N^9/2 - 395*N^8/2 - 434*N^7 - 1195*N^6/2 - 1069*N^5/2 - 369*N^4/2 + 91*N^3 + 118*N^2 + 60*N + 16)*den(N-1)*den(N+2)*den(N)^5*den(N+1)^5*1
  + 1*(-16*N^2 - 16*N - 32)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(-3),N)
  + 1*(4*N^6 + 12*N^5 + 4*N^4 - 12*N^3 - 104*N^2 - 96*N - 64)*den(N-1)*den(N+2)*den(N)^3*den(N+1)^3*S(R(-2),N)
  + 1*(2*N^8 + 22*N^7 + 70*N^6 + 146*N^5 + 228*N^4 + 236*N^3 + 88*N^2 - 24*N - 16)*den(N-1)*den(N+2)*den(N)^4*den(N+1)^4*S(R(1),N)
  + 1*(32*N^2 + 32*N + 64)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,-2),N)
  + 1*(-5*N^6 - 15*N^5 - 45*N^4 - 65*N^3 - 74*N^2 - 44*N - 8)*den(N-1)*den(N+2)*den(N)^3*den(N+1)^3*S(R(1,1),N)
  + 1*(4*N^4 + 8*N^3 + 20*N^2 + 16*N + 16)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,1,1),N)
  + 1*(-4*N^4 - 8*N^3 - 20*N^2 - 16*N - 16)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(1,2),N)
  + 1*(10*N^5 + 22*N^4 + 62*N^3 + 74*N^2 + 80*N + 40)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^3*S(R(2),N)
  + 1*(-2*N^4 - 4*N^3 + 6*N^2 + 8*N + 24)*den(N-1)*den(N+2)*den(N)^2*den(N+1)^2*S(R(3),N)
  ;

L Pgamq21N = Q2*(CF^2*PACF2N + CF*CA*PACFCAN + CF*TF*NF*PACFTFNFN) + SQ2*CF*TF*PBCFTFN;
L Pgamg21N = SQ2*(CF*TF*PGCFTFN + CA*TF*PGCATFN);
