// Prototype: the shipped 4x4 register-tiled, cache-blocked dgemm, changed only
// where it broke the reference's per-element order (ticket 0133 audit).
//
// - op(A) = A (NN, NT): the reference is an axpy form. Each element starts as
//   BETA*C (or ZERO), then C = C + (ALPHA*B(l,j))*A(i,l) for l = 1..K in order.
//   The tile now loads C (beta-scaled on the first K-panel) into the
//   accumulators and multiplies each B value by alpha as it is loaded. K-panels
//   stay: C is the running accumulator between them.
// - op(A) = A**T (TN, TT): the reference is a dot form, TEMP summed from zero
//   over the whole K, then C = ALPHA*TEMP + BETA*C. The tile already did this;
//   only the K-panel split broke it (for K > KC), so this branch does not split K.
// - K = 0: NN/NT only scale C; TN/TT write ALPHA*0 + BETA*C (signed zeros).

/* eslint-disable max-len, max-params, max-statements, max-depth */

const MC = 128;
const NC = 64;
const KC = 256;

// alpha*B for one 4-column tile of one K-panel, interleaved by l (8 KiB).
const PB = new Float64Array( 4 * KC );

function axpyForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, a0, a1, a2, a3, b0, b1, b2, b3, pa0, pa1, pa2, pa3, pb0, pb1;
	let pb2, pb3, pc, pak, pbk, jc, kc, ic, j, i, l, jcEnd, kcEnd, icEnd, kcLen;
	let nb, mb, jj, ii, pa, pb, temp, s1, s2, s3, q0, q1, q2, q3, first;

	s1 = strideC1; s2 = 2 * strideC1; s3 = 3 * strideC1;
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = jc + NC;
		if ( jcEnd > N ) { jcEnd = N; }
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 4 ) );

		for ( kc = 0; kc < K; kc += KC ) {
			kcEnd = kc + KC;
			if ( kcEnd > K ) { kcEnd = K; }
			kcLen = kcEnd - kc;
			first = ( kc === 0 );

			for ( ic = 0; ic < M; ic += MC ) {
				icEnd = ic + MC;
				if ( icEnd > M ) { icEnd = M; }
				mb = ic + ( ( icEnd - ic ) - ( ( icEnd - ic ) % 4 ) );

				for ( j = jc; j < nb; j += 4 ) {
					pb0 = offsetB + ( j * bn ) + ( kc * bk );
					pb1 = pb0 + bn;
					pb2 = pb1 + bn;
					pb3 = pb2 + bn;
					for ( l = 0, pbk = 0; l < kcLen; l++, pbk += bk ) {
						PB[ 4*l ] = alpha * B[ pb0 + pbk ]; PB[ (4*l)+1 ] = alpha * B[ pb1 + pbk ]; PB[ (4*l)+2 ] = alpha * B[ pb2 + pbk ]; PB[ (4*l)+3 ] = alpha * B[ pb3 + pbk ];
					}

					for ( i = ic; i < mb; i += 4 ) {
						pc = offsetC + ( i * strideC1 ) + ( j * strideC2 );
						q0 = pc; q1 = pc + strideC2; q2 = q1 + strideC2; q3 = q2 + strideC2;
						if ( !first ) {
							c00=C[q0]; c10=C[q0+s1]; c20=C[q0+s2]; c30=C[q0+s3];
							c01=C[q1]; c11=C[q1+s1]; c21=C[q1+s2]; c31=C[q1+s3];
							c02=C[q2]; c12=C[q2+s1]; c22=C[q2+s2]; c32=C[q2+s3];
							c03=C[q3]; c13=C[q3+s1]; c23=C[q3+s2]; c33=C[q3+s3];
						} else if ( beta === 0.0 ) {
							c00=0.0; c10=0.0; c20=0.0; c30=0.0;
							c01=0.0; c11=0.0; c21=0.0; c31=0.0;
							c02=0.0; c12=0.0; c22=0.0; c32=0.0;
							c03=0.0; c13=0.0; c23=0.0; c33=0.0;
						} else {
							c00=beta*C[q0]; c10=beta*C[q0+s1]; c20=beta*C[q0+s2]; c30=beta*C[q0+s3];
							c01=beta*C[q1]; c11=beta*C[q1+s1]; c21=beta*C[q1+s2]; c31=beta*C[q1+s3];
							c02=beta*C[q2]; c12=beta*C[q2+s1]; c22=beta*C[q2+s2]; c32=beta*C[q2+s3];
							c03=beta*C[q3]; c13=beta*C[q3+s1]; c23=beta*C[q3+s2]; c33=beta*C[q3+s3];
						}

						pa0 = offsetA + ( i * ar ) + ( kc * ak );
						pa1 = pa0 + ar;
						pa2 = pa1 + ar;
						pa3 = pa2 + ar;

						for ( l = 0; l < kcLen; l++ ) {
							pak = l * ak;
							pbk = 4 * l;
							a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
							b0 = PB[ pbk ]; b1 = PB[ pbk + 1 ]; b2 = PB[ pbk + 2 ]; b3 = PB[ pbk + 3 ];
							c00+=b0*a0; c10+=b0*a1; c20+=b0*a2; c30+=b0*a3;
							c01+=b1*a0; c11+=b1*a1; c21+=b1*a2; c31+=b1*a3;
							c02+=b2*a0; c12+=b2*a1; c22+=b2*a2; c32+=b2*a3;
							c03+=b3*a0; c13+=b3*a1; c23+=b3*a2; c33+=b3*a3;
						}

						C[q0]=c00; C[q0+s1]=c10; C[q0+s2]=c20; C[q0+s3]=c30;
						C[q1]=c01; C[q1+s1]=c11; C[q1+s2]=c21; C[q1+s3]=c31;
						C[q2]=c02; C[q2+s1]=c12; C[q2+s2]=c22; C[q2+s3]=c32;
						C[q3]=c03; C[q3+s1]=c13; C[q3+s2]=c23; C[q3+s3]=c33;
					}
				}

				// Edge rows [mb, icEnd) for columns jc..nb-1
				for ( jj = jc; jj < nb; jj++ ) {
					pb = offsetB + ( jj * bn ) + ( kc * bk );
					for ( ii = mb; ii < icEnd; ii++ ) {
						pc = offsetC + ( ii * strideC1 ) + ( jj * strideC2 );
						if ( !first ) {
							temp = C[ pc ];
						} else if ( beta === 0.0 ) {
							temp = 0.0;
						} else {
							temp = beta * C[ pc ];
						}
						pa = offsetA + ( ii * ar ) + ( kc * ak );
						for ( l = 0; l < kcLen; l++ ) {
							temp += ( alpha * B[ pb + ( l * bk ) ] ) * A[ pa + ( l * ak ) ];
						}
						C[ pc ] = temp;
					}
				}
			}
		}

		// Edge columns [nb, jcEnd) over all rows (scalar, full K)
		for ( jj = nb; jj < jcEnd; jj++ ) {
			pb = offsetB + ( jj * bn );
			for ( ii = 0; ii < M; ii++ ) {
				pc = offsetC + ( ii * strideC1 ) + ( jj * strideC2 );
				temp = ( beta === 0.0 ) ? 0.0 : beta * C[ pc ];
				pa = offsetA + ( ii * ar );
				for ( l = 0; l < K; l++ ) {
					temp += ( alpha * B[ pb + ( l * bk ) ] ) * A[ pa + ( l * ak ) ];
				}
				C[ pc ] = temp;
			}
		}
	}
}

function dotForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, a0, a1, a2, a3, b0, b1, b2, b3, pa0, pa1, pa2, pa3, pb0, pb1;
	let pb2, pb3, pc, pcc, pak, pbk, jc, ic, j, i, l, jcEnd, icEnd;
	let nb, mb, jj, ii, pa, pb, temp;

	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = jc + NC;
		if ( jcEnd > N ) { jcEnd = N; }
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 4 ) );

		for ( ic = 0; ic < M; ic += MC ) {
			icEnd = ic + MC;
			if ( icEnd > M ) { icEnd = M; }
			mb = ic + ( ( icEnd - ic ) - ( ( icEnd - ic ) % 4 ) );

			for ( j = jc; j < nb; j += 4 ) {
				pb0 = offsetB + ( j * bn );
				pb1 = pb0 + bn;
				pb2 = pb1 + bn;
				pb3 = pb2 + bn;

				for ( i = ic; i < mb; i += 4 ) {
					c00=0.0; c10=0.0; c20=0.0; c30=0.0;
					c01=0.0; c11=0.0; c21=0.0; c31=0.0;
					c02=0.0; c12=0.0; c22=0.0; c32=0.0;
					c03=0.0; c13=0.0; c23=0.0; c33=0.0;

					pa0 = offsetA + ( i * ar );
					pa1 = pa0 + ar;
					pa2 = pa1 + ar;
					pa3 = pa2 + ar;

					for ( l = 0; l < K; l++ ) {
						pak = l * ak;
						pbk = l * bk;
						a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
						b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
						c00+=a0*b0; c10+=a1*b0; c20+=a2*b0; c30+=a3*b0;
						c01+=a0*b1; c11+=a1*b1; c21+=a2*b1; c31+=a3*b1;
						c02+=a0*b2; c12+=a1*b2; c22+=a2*b2; c32+=a3*b2;
						c03+=a0*b3; c13+=a1*b3; c23+=a2*b3; c33+=a3*b3;
					}

					pc = offsetC + ( i * strideC1 ) + ( j * strideC2 );
					if ( beta === 0.0 ) {
						pcc = pc;
						C[pcc]=alpha*c00; C[pcc+strideC1]=alpha*c10; C[pcc+2*strideC1]=alpha*c20; C[pcc+3*strideC1]=alpha*c30;
						pcc = pc + strideC2;
						C[pcc]=alpha*c01; C[pcc+strideC1]=alpha*c11; C[pcc+2*strideC1]=alpha*c21; C[pcc+3*strideC1]=alpha*c31;
						pcc = pc + 2*strideC2;
						C[pcc]=alpha*c02; C[pcc+strideC1]=alpha*c12; C[pcc+2*strideC1]=alpha*c22; C[pcc+3*strideC1]=alpha*c32;
						pcc = pc + 3*strideC2;
						C[pcc]=alpha*c03; C[pcc+strideC1]=alpha*c13; C[pcc+2*strideC1]=alpha*c23; C[pcc+3*strideC1]=alpha*c33;
					} else {
						pcc = pc;
						C[pcc]=alpha*c00+beta*C[pcc]; C[pcc+strideC1]=alpha*c10+beta*C[pcc+strideC1]; C[pcc+2*strideC1]=alpha*c20+beta*C[pcc+2*strideC1]; C[pcc+3*strideC1]=alpha*c30+beta*C[pcc+3*strideC1];
						pcc = pc + strideC2;
						C[pcc]=alpha*c01+beta*C[pcc]; C[pcc+strideC1]=alpha*c11+beta*C[pcc+strideC1]; C[pcc+2*strideC1]=alpha*c21+beta*C[pcc+2*strideC1]; C[pcc+3*strideC1]=alpha*c31+beta*C[pcc+3*strideC1];
						pcc = pc + 2*strideC2;
						C[pcc]=alpha*c02+beta*C[pcc]; C[pcc+strideC1]=alpha*c12+beta*C[pcc+strideC1]; C[pcc+2*strideC1]=alpha*c22+beta*C[pcc+2*strideC1]; C[pcc+3*strideC1]=alpha*c32+beta*C[pcc+3*strideC1];
						pcc = pc + 3*strideC2;
						C[pcc]=alpha*c03+beta*C[pcc]; C[pcc+strideC1]=alpha*c13+beta*C[pcc+strideC1]; C[pcc+2*strideC1]=alpha*c23+beta*C[pcc+2*strideC1]; C[pcc+3*strideC1]=alpha*c33+beta*C[pcc+3*strideC1];
					}
				}
			}

			// Edge rows [mb, icEnd) for columns jc..nb-1
			for ( jj = jc; jj < nb; jj++ ) {
				pb = offsetB + ( jj * bn );
				for ( ii = mb; ii < icEnd; ii++ ) {
					temp = 0.0;
					pa = offsetA + ( ii * ar );
					for ( l = 0; l < K; l++ ) {
						temp += A[ pa + ( l * ak ) ] * B[ pb + ( l * bk ) ];
					}
					pc = offsetC + ( ii * strideC1 ) + ( jj * strideC2 );
					C[ pc ] = ( beta === 0.0 ) ? alpha * temp : ( alpha * temp ) + ( beta * C[ pc ] );
				}
			}
		}

		// Edge columns [nb, jcEnd) over all rows
		for ( jj = nb; jj < jcEnd; jj++ ) {
			pb = offsetB + ( jj * bn );
			for ( ii = 0; ii < M; ii++ ) {
				temp = 0.0;
				pa = offsetA + ( ii * ar );
				for ( l = 0; l < K; l++ ) {
					temp += A[ pa + ( l * ak ) ] * B[ pb + ( l * bk ) ];
				}
				pc = offsetC + ( ii * strideC1 ) + ( jj * strideC2 );
				C[ pc ] = ( beta === 0.0 ) ? alpha * temp : ( alpha * temp ) + ( beta * C[ pc ] );
			}
		}
	}
}

function scale( M, N, beta, C, strideC1, strideC2, offsetC ) {
	let pc, i, j;
	for ( j = 0; j < N; j++ ) {
		pc = offsetC + ( j * strideC2 );
		if ( beta === 0.0 ) {
			for ( i = 0; i < M; i++ ) { C[ pc ] = 0.0; pc += strideC1; }
		} else {
			for ( i = 0; i < M; i++ ) { C[ pc ] *= beta; pc += strideC1; }
		}
	}
}

function dgemm( transa, transb, M, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	if ( M === 0 || N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}
	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );
	if ( alpha === 0.0 ) {
		scale( M, N, beta, C, strideC1, strideC2, offsetC );
		return C;
	}
	const ar = ( nota ) ? strideA1 : strideA2;
	const ak = ( nota ) ? strideA2 : strideA1;
	const bk = ( notb ) ? strideB1 : strideB2;
	const bn = ( notb ) ? strideB2 : strideB1;
	if ( nota ) {
		if ( K === 0 ) {
			scale( M, N, beta, C, strideC1, strideC2, offsetC );
		} else {
			axpyForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC );
		}
	} else {
		dotForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC );
	}
	return C;
}

export default dgemm;
