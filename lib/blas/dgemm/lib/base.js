/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines, max-lines-per-function, max-params, max-statements, max-depth */

// VARIABLES //

// Three-level cache-blocking parameters (tuned on Apple M3; conservative values
// that are broadly beneficial across architectures):
const MC = 128;
const NC = 64;
const KC = 256;

// Row blocks with fewer rows than this form alpha*op(B) in the tile rather than packing it:
const SMALLM = 16;

// alpha*op(B) for one 4-column tile of one K-panel, interleaved by l (fixed size, not workspace):
const PB = new Float64Array( 4 * KC );

// Partial dot products of one MC x NC block of C, carried across K-panels (fixed size, not workspace):
const PS = new Float64Array( MC * NC );


// FUNCTIONS //

/**
* Computes `C := alpha*A*op(B) + beta*C` in the reference's axpy order: each element of C starts as `beta*C` (zero when `beta = 0`), then gains `temp*A(i,l)` for `l = 0, ..., K-1` in turn, with `temp = alpha*op(B)(l,j)`.
*
* ## Notes
*
* -   A 4x4 tile of C is loaded into registers and accumulated over one K-panel. `temp` for the tile's four columns is computed once per panel into `PB` and reused by every row tile; a row block of fewer than `SMALLM` rows forms `temp` in the tile instead, where packing would not pay for itself. C is stored between panels and reloaded, which is exact, so the order per element is the reference's.
*
* @private
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {PositiveInteger} K - inner dimension
* @param {number} alpha - scalar multiplier for A*op(B)
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride between rows of A
* @param {integer} ak - stride between columns of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - second input matrix
* @param {integer} bk - stride between rows of op(B)
* @param {integer} bn - stride between columns of op(B)
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
*/
function axpyForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, a0, a1, a2, a3, b0, b1, b2, b3, pa0, pa1, pa2, pa3, pb0, pb1;
	let pb2, pb3, pc, pak, pbk, jc, kc, ic, j, i, l, jcEnd, kcEnd, icEnd, kcLen;
	let nb, mb, jj, ii, pa, pb, temp, q0, q1, q2, q3, first;

	const s1 = strideC1;
	const s2 = 2 * strideC1;
	const s3 = 3 * strideC1;

	// Three-level blocked loop: jc (N-panels of NC), kc (K-panels of KC), ic (M-panels of MC):
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = jc + NC;
		if ( jcEnd > N ) { jcEnd = N; }
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 4 ) ); // last col index rounded down to multiple of 4

		for ( kc = 0; kc < K; kc += KC ) {
			kcEnd = kc + KC;
			if ( kcEnd > K ) { kcEnd = K; }
			kcLen = kcEnd - kc;
			first = ( kc === 0 ); // beta applies on the first K-panel; C is the running sum after it

			for ( ic = 0; ic < M; ic += MC ) {
				icEnd = ic + MC;
				if ( icEnd > M ) { icEnd = M; }
				mb = ic + ( ( icEnd - ic ) - ( ( icEnd - ic ) % 4 ) ); // last row rounded down to multiple of 4

				if ( mb - ic < SMALLM ) {
					// Few rows: TEMP = ALPHA*op(B)(l,j) is formed in the tile (packing would not pay for itself)
					for ( j = jc; j < nb; j += 4 ) {
						pb0 = offsetB + ( j * bn ) + ( kc * bk );
						pb1 = pb0 + bn;
						pb2 = pb1 + bn;
						pb3 = pb2 + bn;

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
								pbk = l * bk;
								a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
								b0 = alpha * B[ pb0 + pbk ]; b1 = alpha * B[ pb1 + pbk ]; b2 = alpha * B[ pb2 + pbk ]; b3 = alpha * B[ pb3 + pbk ];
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
				} else {
					// 4x4 tiled inner kernel, TEMP packed into PB: process 4 rows x 4 cols of C at a time
					for ( j = jc; j < nb; j += 4 ) {
						pb0 = offsetB + ( j * bn ) + ( kc * bk );
						pb1 = pb0 + bn;
						pb2 = pb1 + bn;
						pb3 = pb2 + bn;

						// TEMP = ALPHA*op(B)(l,j) for the tile's four columns:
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

/**
* Computes `C := alpha*A**T*op(B) + beta*C` in the reference's dot order: `temp` sums `A(l,i)*op(B)(l,j)` from zero for `l = 0, ..., K-1`, then `C = alpha*temp` (when `beta = 0`) or `C = alpha*temp + beta*C`.
*
* ## Notes
*
* -   A 4x4 tile of the dot products is accumulated in registers over one K-panel. Between panels the partial sums wait in `PS` (one MC x NC block, so the loop runs jc, ic, then kc); C is written once, after the last panel. The sum is unchanged, so the order per element is the reference's.
*
* @private
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {NonNegativeInteger} K - inner dimension
* @param {number} alpha - scalar multiplier for A**T*op(B)
* @param {Float64Array} A - first input matrix
* @param {integer} ar - stride between rows of op(A)
* @param {integer} ak - stride between columns of op(A)
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - second input matrix
* @param {integer} bk - stride between rows of op(B)
* @param {integer} bn - stride between columns of op(B)
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
*/
function dotForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).
	let c00, c01, c02, c03, c10, c11, c12, c13, c20, c21, c22, c23, c30, c31;
	let c32, c33, a0, a1, a2, a3, b0, b1, b2, b3, pa0, pa1, pa2, pa3, pb0, pb1;
	let pb2, pb3, pc, pcc, pak, pbk, jc, kc, ic, j, i, l, jcEnd, kcEnd, icEnd;
	let kcLen, nb, mb, jj, ii, pa, pb, temp, ps, first, last;

	// Blocked loop: jc (N-panels of NC), ic (M-panels of MC), kc (K-panels of KC):
	for ( jc = 0; jc < N; jc += NC ) {
		jcEnd = jc + NC;
		if ( jcEnd > N ) { jcEnd = N; }
		nb = jc + ( ( jcEnd - jc ) - ( ( jcEnd - jc ) % 4 ) ); // last col index rounded down to multiple of 4

		for ( ic = 0; ic < M; ic += MC ) {
			icEnd = ic + MC;
			if ( icEnd > M ) { icEnd = M; }
			mb = ic + ( ( icEnd - ic ) - ( ( icEnd - ic ) % 4 ) ); // last row rounded down to multiple of 4

			for ( kc = 0; kc < K; kc += KC ) {
				kcEnd = kc + KC;
				if ( kcEnd > K ) { kcEnd = K; }
				kcLen = kcEnd - kc;
				first = ( kc === 0 );
				last = ( kcEnd === K );

				// 4x4 tiled inner kernel: process 4 rows x 4 cols of C at a time
				for ( j = jc; j < nb; j += 4 ) {
					pb0 = offsetB + ( j * bn ) + ( kc * bk );
					pb1 = pb0 + bn;
					pb2 = pb1 + bn;
					pb3 = pb2 + bn;

					for ( i = ic; i < mb; i += 4 ) {
						ps = ( i - ic ) + ( ( j - jc ) * MC );
						if ( first ) {
							c00=0.0; c10=0.0; c20=0.0; c30=0.0;
							c01=0.0; c11=0.0; c21=0.0; c31=0.0;
							c02=0.0; c12=0.0; c22=0.0; c32=0.0;
							c03=0.0; c13=0.0; c23=0.0; c33=0.0;
						} else {
							c00=PS[ps]; c10=PS[ps+1]; c20=PS[ps+2]; c30=PS[ps+3];
							c01=PS[ps+MC]; c11=PS[ps+MC+1]; c21=PS[ps+MC+2]; c31=PS[ps+MC+3];
							c02=PS[ps+(2*MC)]; c12=PS[ps+(2*MC)+1]; c22=PS[ps+(2*MC)+2]; c32=PS[ps+(2*MC)+3];
							c03=PS[ps+(3*MC)]; c13=PS[ps+(3*MC)+1]; c23=PS[ps+(3*MC)+2]; c33=PS[ps+(3*MC)+3];
						}

						pa0 = offsetA + ( i * ar ) + ( kc * ak );
						pa1 = pa0 + ar;
						pa2 = pa1 + ar;
						pa3 = pa2 + ar;

						for ( l = 0; l < kcLen; l++ ) {
							pak = l * ak;
							pbk = l * bk;
							a0 = A[ pa0 + pak ]; a1 = A[ pa1 + pak ]; a2 = A[ pa2 + pak ]; a3 = A[ pa3 + pak ];
							b0 = B[ pb0 + pbk ]; b1 = B[ pb1 + pbk ]; b2 = B[ pb2 + pbk ]; b3 = B[ pb3 + pbk ];
							c00+=a0*b0; c10+=a1*b0; c20+=a2*b0; c30+=a3*b0;
							c01+=a0*b1; c11+=a1*b1; c21+=a2*b1; c31+=a3*b1;
							c02+=a0*b2; c12+=a1*b2; c22+=a2*b2; c32+=a3*b2;
							c03+=a0*b3; c13+=a1*b3; c23+=a2*b3; c33+=a3*b3;
						}

						if ( !last ) {
							PS[ps]=c00; PS[ps+1]=c10; PS[ps+2]=c20; PS[ps+3]=c30;
							PS[ps+MC]=c01; PS[ps+MC+1]=c11; PS[ps+MC+2]=c21; PS[ps+MC+3]=c31;
							PS[ps+(2*MC)]=c02; PS[ps+(2*MC)+1]=c12; PS[ps+(2*MC)+2]=c22; PS[ps+(2*MC)+3]=c32;
							PS[ps+(3*MC)]=c03; PS[ps+(3*MC)+1]=c13; PS[ps+(3*MC)+2]=c23; PS[ps+(3*MC)+3]=c33;
						} else if ( beta === 0.0 ) {
							pc = offsetC + ( i * strideC1 ) + ( j * strideC2 );
							pcc = pc;
							C[pcc]=alpha*c00; C[pcc+strideC1]=alpha*c10; C[pcc+2*strideC1]=alpha*c20; C[pcc+3*strideC1]=alpha*c30;
							pcc = pc + strideC2;
							C[pcc]=alpha*c01; C[pcc+strideC1]=alpha*c11; C[pcc+2*strideC1]=alpha*c21; C[pcc+3*strideC1]=alpha*c31;
							pcc = pc + 2*strideC2;
							C[pcc]=alpha*c02; C[pcc+strideC1]=alpha*c12; C[pcc+2*strideC1]=alpha*c22; C[pcc+3*strideC1]=alpha*c32;
							pcc = pc + 3*strideC2;
							C[pcc]=alpha*c03; C[pcc+strideC1]=alpha*c13; C[pcc+2*strideC1]=alpha*c23; C[pcc+3*strideC1]=alpha*c33;
						} else {
							pc = offsetC + ( i * strideC1 ) + ( j * strideC2 );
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
			}

			// Edge rows [mb, icEnd) for columns jc..nb-1 (scalar, full K)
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

		// Edge columns [nb, jcEnd) over all rows (scalar, full K)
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


// MAIN //

/**
* Performs one of the matrix-matrix operations C := α·op(A)·op(B) + β·C.
*
* ## Notes
*
* -   4×4 register-tiled kernel with three-level (MC×NC×KC) cache blocking, in the reference's order of operations, so results match reference BLAS bit for bit. With `op(A) = A` the reference adds each term `alpha*op(B)(l,j)*A(i,l)` into C in turn (`axpyForm`); otherwise it forms a dot product, then `alpha*temp + beta*C` (`dotForm`).
* -   General-stride formulation: effective row/column strides (ar, ak, bk, bn) are derived from the transpose flags and the caller's strides, so all four transpose combinations (NN/TN/NT/TT) and both row- and column-major layouts are covered without further dispatch.
* -   Speedup vs naive reference: ~4× at cache-resident sizes, ~3.8× for large square matrices, ~13× for row-major inputs (which have poor cache behavior in the naive kernel). See bench/dgemm-opt/ for the full study.
*
* @private
* @param {TransposeOperation} transa - specifies op(A): `'no-transpose'` or `'transpose'`
* @param {TransposeOperation} transb - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} M - number of rows of op(A) and C
* @param {NonNegativeInteger} N - number of columns of op(B) and C
* @param {NonNegativeInteger} K - number of columns of op(A) / rows of op(B)
* @param {number} alpha - scalar multiplier for op(A)*op(B)
* @param {Float64Array} A - first input matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - index offset for A
* @param {Float64Array} B - second input matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - index offset for B
* @param {number} beta - scalar multiplier for C
* @param {Float64Array} C - input/output matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - index offset for C
* @returns {Float64Array} `C`
*/
function dgemm( transa, transb, M, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let pc, j, i;

	if ( M === 0 || N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );

	// Effective row/column strides for A and B after accounting for transposition
	const ar = ( nota ) ? strideA1 : strideA2; // stride along A's row dimension (within a column of op(A))
	const ak = ( nota ) ? strideA2 : strideA1; // stride along A's column dimension (the K loop)
	const bk = ( notb ) ? strideB1 : strideB2; // stride along B's row dimension (the K loop)
	const bn = ( notb ) ? strideB2 : strideB1; // stride along B's column dimension (output columns)

	if ( K === 0 && !nota && alpha !== 0.0 ) {
		// The reference's dot-form branches still form C = alpha*0 (+ beta*C): a non-finite alpha gives NaN, and the sign of a zero can change...
		for ( j = 0; j < N; j++ ) {
			pc = offsetC + ( j * strideC2 );
			for ( i = 0; i < M; i++ ) {
				C[ pc ] = ( beta === 0.0 ) ? alpha * 0.0 : ( alpha * 0.0 ) + ( beta * C[ pc ] );
				pc += strideC1;
			}
		}
		return C;
	}
	if ( alpha === 0.0 || K === 0 ) {
		for ( j = 0; j < N; j++ ) {
			pc = offsetC + ( j * strideC2 );
			if ( beta === 0.0 ) {
				for ( i = 0; i < M; i++ ) { C[ pc ] = 0.0; pc += strideC1; }
			} else {
				for ( i = 0; i < M; i++ ) { C[ pc ] *= beta; pc += strideC1; }
			}
		}
		return C;
	}
	if ( nota ) {
		axpyForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC );
	} else {
		dotForm( M, N, K, alpha, A, ar, ak, offsetA, B, bk, bn, offsetB, beta, C, strideC1, strideC2, offsetC );
	}
	return C;
}


// EXPORTS //

export default dgemm;
