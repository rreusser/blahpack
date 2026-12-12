/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { readdirSync, readFileSync } from 'node:fs';
import ztrmm from './../lib/index.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';
import strided from './../lib/strided.js';
import ztrmmLeftUpperNotrans from './fixtures/ztrmm_left_upper_notrans.json' with { type: 'json' };
import ztrmmLeftLowerNotrans from './fixtures/ztrmm_left_lower_notrans.json' with { type: 'json' };
import ztrmmRightUpperNotrans from './fixtures/ztrmm_right_upper_notrans.json' with { type: 'json' };
import ztrmmLeftUpperConjtrans from './fixtures/ztrmm_left_upper_conjtrans.json' with { type: 'json' };
import ztrmmAlphaZero from './fixtures/ztrmm_alpha_zero.json' with { type: 'json' };
import ztrmmComplexAlpha from './fixtures/ztrmm_complex_alpha.json' with { type: 'json' };
import ztrmmMZero from './fixtures/ztrmm_m_zero.json' with { type: 'json' };
import ztrmmUnitDiag from './fixtures/ztrmm_unit_diag.json' with { type: 'json' };
import ztrmmLeftUpperTrans from './fixtures/ztrmm_left_upper_trans.json' with { type: 'json' };
import ztrmmRightLowerNotrans from './fixtures/ztrmm_right_lower_notrans.json' with { type: 'json' };
import ztrmmLeftLowerTrans from './fixtures/ztrmm_left_lower_trans.json' with { type: 'json' };
import ztrmmLeftLowerConjtrans from './fixtures/ztrmm_left_lower_conjtrans.json' with { type: 'json' };
import ztrmmRightUpperTrans from './fixtures/ztrmm_right_upper_trans.json' with { type: 'json' };
import ztrmmRightUpperConjtrans from './fixtures/ztrmm_right_upper_conjtrans.json' with { type: 'json' };
import ztrmmRightLowerTrans from './fixtures/ztrmm_right_lower_trans.json' with { type: 'json' };
import ztrmmRightLowerConjtrans from './fixtures/ztrmm_right_lower_conjtrans.json' with { type: 'json' };


// FUNCTIONS //

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}

// Build a Complex128Array (column-major) from interleaved [re,im,re,im,...] floats.
function cArr( pairs ) {
	const f = new Float64Array( pairs.length );
	let i;
	for ( i = 0; i < pairs.length; i++ ) {
		f[ i ] = pairs[ i ];
	}
	return new Complex128Array( f.buffer );
}

// Reinterpret Complex128Array to flat float pairs for assertion.
function flat( cx ) {
	return new Float64Array( cx.buffer, cx.byteOffset, cx.length * 2 );
}

function expectFlat( actual, expected, tol, msg ) {
	const f = flat( actual );
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		approxEqual( f[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// Slow naive reference ztrmm for verification.
// Operates on column-major Complex128 interleaved float arrays.
function refZtrmm( side, uplo, transa, diag, M, N, alphaR, alphaI, A, lda, B, ldb ) {
	// A is M x M if side='left', else N x N. Stored column-major with leading dim lda.
	// B is M x N column-major with leading dim ldb. Each entry is 2 floats (re,im).
	const nA = ( side === 'left' ) ? M : N;
	const Bnew = new Float64Array( B.length );
	let i, j, k, sumR, sumI, aR, aI, bR, bI, idxA, idxB, inRange;
	const isUpper = ( uplo === 'upper' );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			sumR = 0;
			sumI = 0;
			if ( side === 'left' ) {
				// Bnew[i,j] = sum_k op(A)[i,k] * B[k,j]
				for ( k = 0; k < nA; k++ ) {
					if ( transa === 'no-transpose' ) {
						// A[i,k]
						if ( isUpper ) {
							inRange = ( i <= k );
						} else {
							inRange = ( i >= k );
						}
						idxA = 2 * ( i + k * lda );
					} else {
						// op(A)[i,k] = A[k,i]
						if ( isUpper ) {
							inRange = ( k <= i );
						} else {
							inRange = ( k >= i );
						}
						idxA = 2 * ( k + i * lda );
					}
					if ( !inRange ) {
						continue;
					}
					aR = A[ idxA ];
					aI = A[ idxA + 1 ];

					// On diagonal:
					if ( ( transa === 'no-transpose' && i === k ) || ( transa !== 'no-transpose' && k === i ) ) {
						if ( diag === 'unit' ) {
							aR = 1;
							aI = 0;
						}
					}
					if ( transa === 'conjugate-transpose' ) {
						aI = -aI;
					}
					idxB = 2 * ( k + j * ldb );
					bR = B[ idxB ];
					bI = B[ idxB + 1 ];
					sumR += aR * bR - aI * bI;
					sumI += aR * bI + aI * bR;
				}
			} else {
				// side='right': Bnew[i,j] = sum_k B[i,k] * op(A)[k,j]
				for ( k = 0; k < nA; k++ ) {
					if ( transa === 'no-transpose' ) {
						// A[k,j]
						if ( isUpper ) {
							inRange = ( k <= j );
						} else {
							inRange = ( k >= j );
						}
						idxA = 2 * ( k + j * lda );
					} else {
						// op(A)[k,j] = A[j,k]
						if ( isUpper ) {
							inRange = ( j <= k );
						} else {
							inRange = ( j >= k );
						}
						idxA = 2 * ( j + k * lda );
					}
					if ( !inRange ) {
						continue;
					}
					aR = A[ idxA ];
					aI = A[ idxA + 1 ];
					if ( ( transa === 'no-transpose' && k === j ) || ( transa !== 'no-transpose' && k === j ) ) {
						if ( diag === 'unit' ) {
							aR = 1;
							aI = 0;
						}
					}
					if ( transa === 'conjugate-transpose' ) {
						aI = -aI;
					}
					idxB = 2 * ( i + k * ldb );
					bR = B[ idxB ];
					bI = B[ idxB + 1 ];
					sumR += bR * aR - bI * aI;
					sumI += bR * aI + bI * aR;
				}
			}
			// Bnew[i,j] = alpha * sum
			Bnew[ 2 * ( i + j * ldb ) ] = alphaR * sumR - alphaI * sumI;
			Bnew[ 2 * ( i + j * ldb ) + 1 ] = alphaR * sumI + alphaI * sumR;
		}
	}
	return Bnew;
}

// Run ztrmm.strided vs reference and assert agreement.
function checkAgainstRef( side, uplo, transa, diag, M, N, alphaR, alphaI, Adata, Bdata ) {
	const lda = ( side === 'left' ) ? M : N;
	const ldb = M;
	const A = cArr( Adata );
	const B = cArr( Bdata );
	const alpha = new Complex128( alphaR, alphaI );
	const expected = refZtrmm( side, uplo, transa, diag, M, N, alphaR, alphaI, Adata, lda, Bdata, ldb );
	ztrmm.strided( side, uplo, transa, diag, M, N, alpha, A, 1, lda, 0, B, 1, ldb, 0 );
	expectFlat( B, expected, 1e-12, side + '/' + uplo + '/' + transa + '/' + diag );
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof ztrmm, 'function', 'is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof ztrmm.strided, 'function', 'has strided method' );
});

test( 'strided throws TypeError for invalid side', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'invalid', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, TypeError );
});

test( 'strided throws TypeError for invalid uplo', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'invalid', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, TypeError );
});

test( 'strided throws TypeError for invalid transa', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'invalid', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, TypeError );
});

test( 'strided throws TypeError for invalid diag', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'invalid', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, TypeError );
});

test( 'strided throws RangeError for negative M', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', -1, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, RangeError );
});

test( 'strided throws RangeError for negative N', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, -1, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	}, RangeError );
});

test( 'strided throws RangeError for zero strideA1', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 0, 2, 0, B, 1, 2, 0 );
	}, RangeError );
});

test( 'strided throws RangeError for zero strideA2', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 0, 0, B, 1, 2, 0 );
	}, RangeError );
});

test( 'strided throws RangeError for zero strideB1', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 0, 2, 0 );
	}, RangeError );
});

test( 'strided throws RangeError for zero strideB2', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
	assert.throws( function f() {
		ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 0, 0 );
	}, RangeError );
});

// Quick-return tests
test( 'strided M=0 returns B unchanged', function t() {
	const Bdata = [ 1, 2, 3, 4 ];
	const B = cArr( Bdata );
	const A = cArr( [ 1, 0 ] );
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, new Complex128( 5, 5 ), A, 1, 1, 0, B, 1, 1, 0 );
	expectFlat( B, Bdata, 1e-15, 'B' );
});

test( 'strided N=0 returns B unchanged', function t() {
	const Bdata = [ 1, 2, 3, 4 ];
	const B = cArr( Bdata );
	const A = cArr( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 0, new Complex128( 5, 5 ), A, 1, 2, 0, B, 1, 2, 0 );
	expectFlat( B, Bdata, 1e-15, 'B' );
});

test( 'strided alpha=0 zeroes B (left/upper/no-transpose)', function t() {
	const B = cArr( [ 7, 8, 9, 10, 11, 12, 13, 14 ] );
	const A = cArr( [ 1, 1, 0, 0, 2, 2, 3, 3 ] );
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	expectFlat( B, [ 0, 0, 0, 0, 0, 0, 0, 0 ], 1e-15, 'B' );
});

test( 'strided alpha=0 zeroes B (right/lower/conjugate-transpose)', function t() {
	const B = cArr( [ 7, 8, 9, 10, 11, 12, 13, 14 ] );
	const A = cArr( [ 1, 1, 0, 0, 2, 2, 3, 3 ] );
	ztrmm.strided( 'right', 'lower', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	expectFlat( B, [ 0, 0, 0, 0, 0, 0, 0, 0 ], 1e-15, 'B' );
});

test( 'strided alpha=0 sets B to zero and writes nothing outside it', function t() {
	const A = cArr( [ 1, 1, 0, 0, 0, 0, 2, 2, 3, 3, 0, 0, 4, 4, 5, 5, 6, 6 ] );
	const ld = 4;
	let Bv;
	let B;
	let p;
	let i;
	let j;

	// B is 3x2 (complex) at offset 1 with a leading dimension of 4, in a buffer of 4x3: padding on every side.
	B = new Complex128Array( 13 );
	Bv = new Float64Array( B.buffer );
	Bv.fill( 99.0 );
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			p = 2 * ( 1 + i + ( ld * j ) );
			Bv[ p ] = ( 3 * j ) + i + 1;
			Bv[ p + 1 ] = -1.0;
		}
	}
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, new Complex128( 0, 0 ), A, 1, 3, 0, B, 1, ld, 1 ); // eslint-disable-line max-len
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			p = 2 * ( 1 + i + ( ld * j ) );
			assert.ok( Object.is( Bv[ p ], 0.0 ) && Object.is( Bv[ p + 1 ], 0.0 ), 'B(' + i + ',' + j + ')' );
			Bv[ p ] = 99.0;
			Bv[ p + 1 ] = 99.0;
		}
	}
	for ( i = 0; i < Bv.length; i++ ) {
		assert.strictEqual( Bv[ i ], 99.0, 'untouched entry ' + i );
	}
});

// Combinations: side x uplo x transa x diag, all 16, against the reference.
( function combinations() {
	const sides = [ 'left', 'right' ];
	const uplos = [ 'upper', 'lower' ];
	const transas = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
	const diags = [ 'unit', 'non-unit' ];
	let i, j, k, l;

	// 2x2 example: A = [[1+i, 2-i], [0.3-0.4i, 3+0.5i]] (full storage; only the relevant triangle is read)

	// B = [[1, 0+1i], [-1+0.5i, 2-2i]]
	const Adata2 = [ 1, 1, 0.3, -0.4, 2, -1, 3, 0.5 ];
	const Bdata2 = [ 1, 0, -1, 0.5, 0, 1, 2, -2 ];
	for ( i = 0; i < sides.length; i++ ) {
		for ( j = 0; j < uplos.length; j++ ) {
			for ( k = 0; k < transas.length; k++ ) {
				for ( l = 0; l < diags.length; l++ ) {
					( function inner( S, U, T, D ) {
						test( 'strided combo ' + S + '/' + U + '/' + T + '/' + D + ' (M=N=2)', function t() {
							checkAgainstRef( S, U, T, D, 2, 2, 0.5, -0.7, Adata2.slice(), Bdata2.slice() );
						});
					})( sides[ i ], uplos[ j ], transas[ k ], diags[ l ] );
				}
			}
		}
	}
})();

// Specific transpose-vs-conjugate-transpose check with imaginary off-diagonal.
test( 'strided transpose vs conjugate-transpose differ for complex A (left/upper)', function t() {
	// A = [[1, 0+2i], [0, 1]] (upper, non-unit)
	// B = [[1, 0], [0, 1]]
	// Alpha = 1
	// transpose: op(A)[0,0]=1, op(A)[1,0]=0+2i, op(A)[0,1]=0, op(A)[1,1]=1
	//   B := A^T * B = [[1,0],[2i,1]]
	// conjugate-transpose: op(A)[1,0]=0-2i
	//   B := A^H * B = [[1,0],[-2i,1]]
	const Adata = [ 1, 0, 0, 0, 0, 2, 1, 0 ];
	const Bdata = [ 1, 0, 0, 0, 0, 0, 1, 0 ];
	const A1 = cArr( Adata.slice() );
	const B1 = cArr( Bdata.slice() );
	ztrmm.strided( 'left', 'upper', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A1, 1, 2, 0, B1, 1, 2, 0 );
	expectFlat( B1, [ 1, 0, 0, 2, 0, 0, 1, 0 ], 1e-12, 'transpose' );
	const A2 = cArr( Adata.slice() );
	const B2 = cArr( Bdata.slice() );
	ztrmm.strided( 'left', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A2, 1, 2, 0, B2, 1, 2, 0 );
	expectFlat( B2, [ 1, 0, 0, -2, 0, 0, 1, 0 ], 1e-12, 'conj-transpose' );
});

// Hand-verified case for left/upper/no-transpose/non-unit, alpha=1.
test( 'strided hand-verified left/upper/no-transpose/non-unit', function t() {
	// A = [[2, 3], [0, 4]]; B = [[1, 0], [0, 1]]; alpha = 1
	// A*B = A = [[2,3],[0,4]]
	const A = cArr( [ 2, 0, 0, 0, 3, 0, 4, 0 ] );
	const B = cArr( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	expectFlat( B, [ 2, 0, 0, 0, 3, 0, 4, 0 ], 1e-12, 'B' );
});

// Hand-verified for right/lower/no-transpose/unit
test( 'strided hand-verified right/lower/no-transpose/unit', function t() {
	// A = [[1, 0], [5, 1]] (lower, unit means diag=1 implicit)
	// B = [[1, 1], [1, 1]]; alpha = 1
	// B*A: [1*1+1*5, 1*0+1*1; 1*1+1*5, 1*0+1*1] = [[6,1],[6,1]]
	const A = cArr( [ 999, 999, 5, 0, 0, 0, 999, 999 ] ); // unit: diagonal ignored
	const B = cArr( [ 1, 0, 1, 0, 1, 0, 1, 0 ] );
	ztrmm.strided( 'right', 'lower', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0 );
	expectFlat( B, [ 6, 0, 6, 0, 1, 0, 1, 0 ], 1e-12, 'B' );
});

// Larger 3x3 against the reference for extra coverage.
test( 'strided 3x3 against reference (all combos)', function t() {
	const sides = [ 'left', 'right' ];
	const uplos = [ 'upper', 'lower' ];
	const transas = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
	const diags = [ 'unit', 'non-unit' ];
	let i, j, k, l;

	// 3x3 A, 3x3 B.
	const Adata = [
		1, 0.1, 0.2, -0.3, 0.4, 0.5,
		0.6, 0.7, 2, 0.2, 0.8, -0.9,
		1, -1, 0.5, 0.5, 3, 0.3
	];
	const Bdata = [
		1, 1, 0, 1, -1, 0,
		2, -2, 1, 0, 0, 1,
		3, 0, 0.5, 0.5, 1, 1
	];
	for ( i = 0; i < sides.length; i++ ) {
		for ( j = 0; j < uplos.length; j++ ) {
			for ( k = 0; k < transas.length; k++ ) {
				for ( l = 0; l < diags.length; l++ ) {
					checkAgainstRef( sides[ i ], uplos[ j ], transas[ k ], diags[ l ], 3, 3, 0.7, 0.3, Adata.slice(), Bdata.slice() );
				}
			}
		}
	}
});

// 3x2 (M != N) for side='left' edge cases.
test( 'strided M=3 N=2 left/upper/no-transpose/non-unit', function t() {
	const A = cArr([
		1, 0, 0, 0, 0, 0,
		0.5, 0.5, 2, 0, 0, 0,
		1, -1, 0.3, 0.3, 3, 0
	]);
	const B = cArr( [ 1, 0, 0, 1, 1, 1, 2, 0, 0, 2, 1, 2 ] );

	// Run; just verify it doesn't throw and result is finite.
	ztrmm.strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0 );
	const f = flat( B );
	let i;
	for ( i = 0; i < f.length; i++ ) {
		assert.ok( Number.isFinite( f[ i ] ), 'B[' + i + '] is finite' );
	}
});


// BASIC REFERENCE CASES //

// Inputs of the first sixteen cases of test/fortran/test_ztrmm.f90: A and B are 4x4 column-major (LDA = LDB = 4), zero except the entries listed as [ row, col, re, im ] (1-based).
const BASIC_UPPER = [ [ 1, 1, 2, 1 ], [ 1, 2, 3, 1 ], [ 2, 2, 4, 2 ] ];
const BASIC_LOWER = [ [ 1, 1, 2, 1 ], [ 2, 1, 3, 1 ], [ 2, 2, 4, 2 ] ];
const BASIC_B = [ [ 1, 1, 1, 0 ], [ 2, 1, 0, 1 ], [ 1, 2, 0, 1 ], [ 2, 2, 1, 0 ] ];
const BASIC_CASES = [
	[ ztrmmLeftUpperNotrans, 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmLeftLowerNotrans, 'left', 'lower', 'no-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ],
	[ ztrmmRightUpperNotrans, 'right', 'upper', 'no-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmLeftUpperConjtrans, 'left', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmAlphaZero, 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, [ 0, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmComplexAlpha, 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, [ 0, 1 ], [ [ 1, 1, 1, 0 ], [ 2, 2, 1, 0 ] ], [ [ 1, 1, 1, 0 ], [ 2, 1, 0, 1 ], [ 1, 2, 2, 0 ], [ 2, 2, 0, 2 ] ] ],
	[ ztrmmMZero, 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, [ 1, 0 ], [ [ 1, 1, 1, 0 ], [ 2, 2, 1, 0 ] ], [ [ 1, 1, 99, 99 ] ], 1, 1 ],
	[ ztrmmUnitDiag, 'left', 'upper', 'no-transpose', 'unit', 2, 2, [ 1, 0 ], [ [ 1, 1, 99, 99 ], [ 1, 2, 2, 1 ], [ 2, 2, 99, 99 ] ], BASIC_B ],
	[ ztrmmLeftUpperTrans, 'left', 'upper', 'transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmRightLowerNotrans, 'right', 'lower', 'no-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ],
	[ ztrmmLeftLowerTrans, 'left', 'lower', 'transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ],
	[ ztrmmLeftLowerConjtrans, 'left', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ],
	[ ztrmmRightUpperTrans, 'right', 'upper', 'transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmRightUpperConjtrans, 'right', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_UPPER, BASIC_B ],
	[ ztrmmRightLowerTrans, 'right', 'lower', 'transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ],
	[ ztrmmRightLowerConjtrans, 'right', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, [ 1, 0 ], BASIC_LOWER, BASIC_B ]
];

/**
* Builds a 4x4 column-major complex matrix from [ row, col, re, im ] entries (1-based).
*
* @private
* @param {Array} entries - nonzero entries
* @returns {Complex128Array} matrix
*/
function basicMatrix( entries ) {
	const f = new Float64Array( 32 );
	let e;
	for ( e of entries ) {
		f[ 2 * ( ( ( e[ 1 ] - 1 ) * 4 ) + e[ 0 ] - 1 ) ] = e[ 2 ];
		f[ ( 2 * ( ( ( e[ 1 ] - 1 ) * 4 ) + e[ 0 ] - 1 ) ) + 1 ] = e[ 3 ];
	}
	return new Complex128Array( f.buffer );
}

test( 'ztrmm: basic cases match the reference fixtures', function t() {
	let out, tc, A, B, f, M, N, i, j, k;
	for ( tc of BASIC_CASES ) {
		A = basicMatrix( tc[ 8 ] );
		B = basicMatrix( tc[ 9 ] );
		ztrmm.strided( tc[ 1 ], tc[ 2 ], tc[ 3 ], tc[ 4 ], tc[ 5 ], tc[ 6 ], new Complex128( tc[ 7 ][ 0 ], tc[ 7 ][ 1 ] ), A, 1, 4, 0, B, 1, 4, 0 );

		// The Fortran program prints the leading M-by-N block of B (1-by-1 for the M = 0 case):
		M = ( tc.length > 10 ) ? tc[ 10 ] : tc[ 5 ];
		N = ( tc.length > 10 ) ? tc[ 11 ] : tc[ 6 ];
		f = flat( B );
		out = [];
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				k = 2 * ( ( j * 4 ) + i );
				out.push( f[ k ], f[ k + 1 ] );
			}
		}
		assert.strictEqual( out.length, tc[ 0 ].b.length, tc[ 0 ].name + ': length' );
		for ( i = 0; i < out.length; i++ ) {
			approxEqual( out[ i ], tc[ 0 ].b[ i ], 1e-14, tc[ 0 ].name + ': b[' + i + ']' );
		}
	}
});


// ZERO SKIPS (ticket 0156) //

// The reference skips an update whose multiplier is (0,0) (`IF (B(K,J).NE.ZERO)`
// on the left with no transpose, `IF (A(K,J).NE.ZERO)` on the right). A call
// that the skips can change (an Inf or NaN in alpha or in the part of A that
// is read, a (0,0) on a non-unit diagonal of a solve, or on the right a zero in
// A next to an Inf or NaN in B) runs the reference order with those skips, so
// it must match the Fortran fixtures bit for bit, signed zeros included. The
// b_inf left cases run the tiled path, which recomputes a zero part with the
// reference's skips.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_RE = /^(nonfinite|zero_diag|b_inf|alpha_inf|one_skip|a_inf)_(left|right)_(upper|lower)_([ntc])_([nu])$/;
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return ZS_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});
const ZS_TRANS = {
	'n': 'no-transpose',
	't': 'transpose',
	'c': 'conjugate-transpose'
};

// [ strideX1, strideX2, offsetX ] (complex elements) for a 5x5 matrix in a 27-element buffer:
const ZS_LAYOUTS = [
	[ 1, 5, 0 ],
	[ 5, 1, 0 ],
	[ -1, -5, 26 ],
	[ -5, 1, 22 ]
];

// Strict entries of the one_skip case that replace the zeros of A (index into the strict list below):
const ONE_SKIP = {
	'0': [ 0.5, -0.25 ],
	'5': [ -1, 0.5 ],
	'9': [ 0.75, 0 ]
};

/**
* Returns the 5x5 A and B (column-major, interleaved) of the Fortran zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function zsMatrices( kind ) {
	const A = new Float64Array( 50 );
	const B = new Float64Array( 50 );
	const br = [
		0, -0, 0, 0, -0,
		1, -0, 0, 0, 0,
		-0, 2, 0, 1, 0,
		3, -1, 0.5, 2, -4,
		0, 0, -0, 0, 1
	];
	const strict = [
		[ 0, 1, 0, 0 ], [ 0, 2, 1.25, 0.625 ], [ 0, 3, 1.5, 0.75 ], [ 0, 4, -2, -1 ],
		[ 1, 2, 0.25, 0.125 ], [ 1, 3, 0, 0.75 ], [ 1, 4, -0.75, -0.375 ], [ 2, 3, 3, 1.5 ],
		[ 2, 4, -0.5, -0.25 ], [ 3, 4, 0, 0 ]
	];
	const diag = [ 2, 1, -1, 0.5, 4, -1, 0.5, 0.25, -3, 0 ];
	let re;
	let im;
	let i;
	let j;
	let k;
	for ( k = 0; k < strict.length; k++ ) {
		re = strict[ k ][ 2 ];
		im = strict[ k ][ 3 ];
		if ( kind === 'nonfinite' && k === 1 ) {
			re = Infinity;
			im = 1;
		} else if ( kind === 'nonfinite' && k === 6 ) {
			re = 0;
			im = NaN;
		} else if ( kind === 'a_inf' && k === 3 ) {
			// The far corner of the strict triangle: the last entry a scan of A reads along a row or a column.
			re = Infinity;
			im = -1;
		} else if ( kind === 'one_skip' && ONE_SKIP[ k ] ) {
			re = ONE_SKIP[ k ][ 0 ];
			im = ONE_SKIP[ k ][ 1 ];
		}
		i = strict[ k ][ 0 ];
		j = strict[ k ][ 1 ];
		A[ 2 * ( i + ( 5 * j ) ) ] = re;
		A[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = im;
		A[ 2 * ( j + ( 5 * i ) ) ] = re;
		A[ ( 2 * ( j + ( 5 * i ) ) ) + 1 ] = im;
	}
	for ( k = 0; k < 5; k++ ) {
		A[ 12 * k ] = diag[ 2 * k ];
		A[ ( 12 * k ) + 1 ] = diag[ ( 2 * k ) + 1 ];
	}
	if ( kind === 'one_skip' ) {
		A[ 24 ] = 1;
		A[ 25 ] = 0;
	}
	if ( kind === 'zero_diag' ) {
		A[ 12 ] = 0;
		A[ 13 ] = 0;
		A[ 36 ] = 0;
		A[ 37 ] = 0;
	}
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			re = br[ i + ( 5 * j ) ];
			B[ 2 * ( i + ( 5 * j ) ) ] = re;
			if ( re !== 0 ) {
				im = -0.25 * re;
			} else {
				im = ( ( i + j ) % 2 === 0 ) ? -0.0 : 0.0;
			}
			B[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = im;
		}
	}
	if ( kind === 'b_inf' || kind === 'one_skip' ) {
		B[ 2 * 17 ] = Infinity;
		B[ ( 2 * 17 ) + 1 ] = 0;
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Copies a column-major interleaved 5x5 matrix into a poisoned 27-element complex buffer.
*
* @private
* @param {Float64Array} src - column-major interleaved source
* @param {Array} layout - strides and offset, in complex elements
* @param {Function} keep - predicate on (row, column): copy the entry, else poison it
* @param {number} poison - value of every part not copied
* @returns {Complex128Array} buffer
*/
function zsPlace( src, layout, keep, poison ) {
	const out = new Float64Array( 54 ).fill( poison );
	let p;
	let i;
	let j;
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			if ( keep( i, j ) ) {
				p = 2 * ( layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) );
				out[ p ] = src[ 2 * ( i + ( 5 * j ) ) ];
				out[ p + 1 ] = src[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ];
			}
		}
	}
	return new Complex128Array( out.buffer );
}

/**
* Returns the alpha of a Fortran zero-skip case.
*
* @private
* @param {string} kind - case kind
* @param {string} diag - diagonal type
* @returns {Complex128} alpha
*/
function zsAlpha( kind, diag ) {
	if ( kind === 'alpha_inf' ) {
		return new Complex128( Infinity, 0.0 );
	}
	if ( kind === 'one_skip' ) {
		return new Complex128( 1.0, 0.0 );
	}
	return ( diag === 'unit' ) ? new Complex128( -2.0, 0.5 ) : new Complex128( 1.0, 0.0 );
}

/**
* Asserts that doubles match a Fortran fixture's bit patterns, signed zeros included, in both modes: `ztrmm` has no
* mixed real/complex arithmetic (CONVENTIONS C6), so nothing depends on the mode. Any NaN matches any NaN (its sign
* and payload are the processor's).
*
* @private
* @param {Collection<number>} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function assertBits( actual, hex, msg ) {
	let e;
	let i;
	assertReference( actual, hex, msg );
	for ( i = 0; i < hex.length; i++ ) {
		e = fromHex( hex[ i ] );
		assert.ok( Object.is( actual[ i ], e ) || ( Number.isNaN( actual[ i ] ) && Number.isNaN( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

test( 'ztrmm: zero skips with non-finite values match the reference (ticket 0156)', function t() {
	const failed = [];
	let layout;
	let upper;
	let diag;
	let side;
	let out;
	let tc;
	let poison;
	let mt;
	let Bv;
	let m;
	let A;
	let B;
	let M;
	let N;
	let p;
	let i;
	let j;
	assert.ok( ZS_CASES.length >= 60, 'loaded the zero-skip fixtures' );
	for ( tc of ZS_CASES ) {
		m = ZS_RE.exec( tc.name );
		side = m[ 2 ];
		upper = ( m[ 3 ] === 'upper' );
		diag = ( m[ 5 ] === 'u' ) ? 'unit' : 'non-unit';
		M = ( side === 'left' ) ? 5 : 4;
		N = ( side === 'left' ) ? 4 : 5;
		mt = zsMatrices( m[ 1 ] );
		for ( layout of ZS_LAYOUTS ) {
			// Poison what the routine must not read: the other triangle, and the diagonal when unit. With NaN a stray
			// read shows; with a finite poison a scan that reads the wrong entries cannot hide a missed Inf behind a NaN.
			for ( poison of [ NaN, 0.5 ] ) {
				A = zsPlace( mt.A, layout, function keepA( r, c ) {
					if ( r === c ) {
						return diag === 'non-unit';
					}
					return ( upper ) ? ( r < c ) : ( r > c );
				}, poison );
				B = zsPlace( mt.B, layout, function keepB() {
					return true;
				}, NaN );
				strided( side, m[ 3 ], ZS_TRANS[ m[ 4 ] ], diag, M, N, zsAlpha( m[ 1 ], diag ), A, layout[ 0 ], layout[ 1 ], layout[ 2 ], B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
				Bv = new Float64Array( B.buffer );
				out = new Float64Array( 50 );
				for ( j = 0; j < 5; j++ ) {
					for ( i = 0; i < 5; i++ ) {
						p = 2 * ( layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) );
						out[ 2 * ( i + ( 5 * j ) ) ] = Bv[ p ];
						out[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = Bv[ p + 1 ];
					}
				}
				try {
					assertBits( out, tc.B, tc.name );
				} catch ( err ) {
					failed.push( tc.name + ' (layout ' + layout.join( ',' ) + ', poison ' + poison + '): ' + err.message );
				}
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every zero-skip case matches' );
});

// The choice between the tiled path and the reference order must not depend on the storage: the scans read only
// the triangle of A (with its diagonal when non-unit) and B, so a result is bit-identical across layouts whose
// unread storage holds a finite value, (1,0), or NaN, or ends right after the matrix. The cases put a (0,0) in A's
// strict triangle (on the right the B scan decides), and (1,0) alpha with an Inf in B (the scaling check).

// [ order, padding, poison ]: column- or row-major, leading-dimension padding, unread storage (null: none, tight).
const RT_LAYOUTS = [
	[ 'col', 0, null, false ],
	[ 'row', 0, null, false ],
	[ 'col', 0, null, true ],
	[ 'col', 2, [ 1.0, 0.0 ], false ],
	[ 'row', 2, [ NaN, NaN ], false ],
	[ 'row', 1, [ 1.0, 0.0 ], true ],
	[ 'col', 1, [ NaN, NaN ], true ]
];

/**
* Places a column-major interleaved m-by-n matrix in storage of the given layout.
*
* @private
* @param {Float64Array} src - column-major interleaved source
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {Array} layout - layout
* @param {Function} keep - predicate on (row, column): copy the entry, else leave the fill
* @returns {Object} buffer, strides and offset (complex elements)
*/
function rtPlace( src, m, n, layout, keep ) {
	const ld = ( ( layout[ 0 ] === 'col' ) ? m : n ) + layout[ 1 ];
	const span = ld * ( ( layout[ 0 ] === 'col' ) ? n : m );
	const fill = layout[ 2 ];
	const pad = ( fill ) ? 2 * span : 0;
	const out = new Float64Array( 2 * ( span + ( 2 * pad ) ) );
	let s1 = ( layout[ 0 ] === 'col' ) ? 1 : ld;
	let s2 = ( layout[ 0 ] === 'col' ) ? ld : 1;
	let off = pad;
	let p;
	let i;
	let j;
	if ( layout[ 3 ] ) {
		off += ( ( m - 1 ) * s1 ) + ( ( n - 1 ) * s2 );
		s1 = -s1;
		s2 = -s2;
	}
	for ( i = 0; i < out.length; i += 2 ) {
		out[ i ] = ( fill ) ? fill[ 0 ] : 0.0;
		out[ i + 1 ] = ( fill ) ? fill[ 1 ] : 0.0;
	}
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			if ( keep( i, j ) ) {
				p = 2 * ( off + ( i * s1 ) + ( j * s2 ) );
				out[ p ] = src[ 2 * ( i + ( m * j ) ) ];
				out[ p + 1 ] = src[ ( 2 * ( i + ( m * j ) ) ) + 1 ];
			}
		}
	}
	return {
		'data': new Complex128Array( out.buffer ),
		's1': s1,
		's2': s2,
		'off': off
	};
}

/**
* Returns a deterministic pseudo-random column-major interleaved m-by-n matrix.
*
* @private
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {integer} seed - seed
* @returns {Float64Array} matrix
*/
function rtRandom( m, n, seed ) {
	const out = new Float64Array( 2 * m * n );
	let x = seed;
	let i;
	for ( i = 0; i < out.length; i++ ) {
		x = ( ( x * 1103515245 ) + 12345 ) % 2147483648;
		out[ i ] = ( x / 1073741824 ) - 1.0;
	}
	return out;
}

test( 'ztrmm: the choice of the reference order does not depend on the storage layout (ticket 0156)', function t() {
	const failed = [];
	const kinds = [ 'random', 'zeros', 'scaling' ];
	let layout;
	let transa;
	let first;
	let upper;
	let alpha;
	let kind;
	let side;
	let diag;
	let out;
	let na;
	let Ad;
	let Bd;
	let Ap;
	let Bp;
	let Bv;
	let M;
	let N;
	let p;
	let i;
	let j;
	M = 5;
	N = 7;
	for ( kind of kinds ) {
		for ( side of [ 'left', 'right' ] ) {
			for ( upper of [ true, false ] ) {
				for ( transa of [ 'no-transpose', 'transpose', 'conjugate-transpose' ] ) {
					for ( diag of [ 'non-unit', 'unit' ] ) {
						na = ( side === 'left' ) ? M : N;
						Ad = rtRandom( na, na, 7 );
						Bd = rtRandom( M, N, 11 );
						alpha = new Complex128( 0.75, -0.5 );
						if ( kind === 'zeros' ) {
							// (0,0) entries in both triangles, and signed zeros in B:
							for ( i = 0; i < na; i++ ) {
								j = ( i + 2 ) % na;
								Ad[ 2 * ( i + ( na * j ) ) ] = 0.0;
								Ad[ ( 2 * ( i + ( na * j ) ) ) + 1 ] = 0.0;
							}
							Bd[ 0 ] = -0.0;
							Bd[ 1 ] = 0.0;
							Bd[ 6 ] = 0.0;
							Bd[ 7 ] = -0.0;
						} else if ( kind === 'scaling' ) {
							alpha = new Complex128( 1.0, 0.0 );
							Bd[ 2 * ( ( M * 3 ) + 1 ) ] = Infinity;
						}
						first = null;
						for ( layout of RT_LAYOUTS ) {
							Ap = rtPlace( Ad, na, na, layout, function keepA( r, c ) {
								if ( r === c ) {
									return diag === 'non-unit';
								}
								return ( upper ) ? ( r < c ) : ( r > c );
							});
							Bp = rtPlace( Bd, M, N, layout, function keepB() {
								return true;
							});
							strided( side, ( upper ) ? 'upper' : 'lower', transa, diag, M, N, alpha, Ap.data, Ap.s1, Ap.s2, Ap.off, Bp.data, Bp.s1, Bp.s2, Bp.off ); // eslint-disable-line max-len
							Bv = new Float64Array( Bp.data.buffer );
							out = [];
							for ( j = 0; j < N; j++ ) {
								for ( i = 0; i < M; i++ ) {
									p = 2 * ( Bp.off + ( i * Bp.s1 ) + ( j * Bp.s2 ) );
									out.push( Bv[ p ], Bv[ p + 1 ] );
								}
							}
							if ( first === null ) {
								first = out;
							} else {
								for ( i = 0; i < out.length; i++ ) {
									if ( !Object.is( out[ i ], first[ i ] ) ) {
										failed.push( kind + ' ' + side + ' ' + upper + ' ' + transa + ' ' + diag + ' layout ' + layout.join( ',' ) + ' [' + i + ']: ' + out[ i ] + ' vs ' + first[ i ] ); // eslint-disable-line max-len
										break;
									}
								}
							}
						}
					}
				}
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every layout gives the same bits' );
});


// REFERENCE ORDER (ticket 0133) //

// The kernel sums each element in the reference's order, so every layout of the same logical matrices gives
// gfortran's bits. The fixtures cover every side/uplo/transa/diag combination, the 2x2 tile, the odd remainder row
// and edge column, and on the right tile rows longer than the packed strip with more than one column block. The
// `_zeros` cases have zero-heavy integer data, whose zero results take their signs from the reference's skips; the
// `_tiny` cases scale B (all of it, or the second half of its storage) so that some alpha*B(K,J) underflow to (0,0),
// which the reference does not skip.

const RO_DIR = new URL( './fixtures/', import.meta.url );
const RO_CASES = readdirSync( RO_DIR ).filter( function isCase( f ) {
	return /^reforder_/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, RO_DIR ), 'utf8' ) );
});
const RO_SIDE = {
	'L': 'left',
	'R': 'right'
};
const RO_UPLO = {
	'U': 'upper',
	'L': 'lower'
};
const RO_TRANS = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};
const RO_DIAG = {
	'N': 'non-unit',
	'U': 'unit'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30).
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @returns {Float64Array} filled array
*/
function roFill( n, st ) {
	const out = new Float64Array( n );
	let s;
	let u;
	let k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out[ k ] = ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 );
			break;
		case 1:
			out[ k ] = 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) );
			break;
		case 2:
			out[ k ] = -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) );
			break;
		default:
			out[ k ] = u - 0.5;
		}
	}
	return out;
}

/**
* Makes data zero-heavy like the Fortran fixture program's `zap`: complex element `c` (1-based) becomes (0,0) with signs from `c`, a small integer pair in [-2, 2], or keeps its value, chosen by `(37*c + key) mod 11`.
*
* @private
* @param {Float64Array} arr - interleaved data, modified in place
* @param {integer} key - key
*/
function roZap( arr, key ) {
	let h;
	let c;
	for ( c = 1; c <= arr.length / 2; c++ ) {
		h = ( ( 37 * c ) + key ) % 11;
		if ( h < 3 ) {
			arr[ ( 2 * c ) - 2 ] = ( c % 2 === 0 ) ? -0.0 : 0.0;
			arr[ ( 2 * c ) - 1 ] = ( c % 3 === 0 ) ? -0.0 : 0.0;
		} else if ( h < 8 ) {
			arr[ ( 2 * c ) - 2 ] = ( ( ( 13 * c ) + key ) % 5 ) - 2;
			arr[ ( 2 * c ) - 1 ] = ( ( ( 7 * c ) + key ) % 5 ) - 2;
		}
	}
}

/**
* Copies a column-major matrix (interleaved doubles, leading dimension `ld`) into new NaN-poisoned storage of a given layout.
*
* @private
* @param {Float64Array} src - column-major source
* @param {PositiveInteger} ld - leading dimension of `src` (complex elements)
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @param {Function} keep - predicate on (row, column): copy the entry, else leave it NaN
* @returns {Object} `{ buf, s1, s2, off }` (strides and offset in complex elements)
*/
function roStore( src, ld, rows, cols, layout, keep ) {
	let off;
	let s1;
	let s2;
	let i;
	let j;
	let p;
	let q;
	if ( layout === 'col' ) {
		s1 = 1;
		s2 = rows;
		off = 0;
	} else if ( layout === 'row' ) {
		s1 = cols;
		s2 = 1;
		off = 0;
	} else if ( layout === 'reversed' ) {
		s1 = -cols;
		s2 = 1;
		off = ( rows - 1 ) * cols;
	} else {
		s1 = 2;
		s2 = ( 2 * rows ) + 3;
		off = 1;
	}
	const buf = new Float64Array( 2 * ( off + 1 + ( Math.abs( s1 ) * rows ) + ( Math.abs( s2 ) * cols ) ) ).fill( NaN ); // eslint-disable-line max-len
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			if ( keep( i, j ) ) {
				p = 2 * ( off + ( i * s1 ) + ( j * s2 ) );
				q = 2 * ( i + ( j * ld ) );
				buf[ p ] = src[ q ];
				buf[ p + 1 ] = src[ q + 1 ];
			}
		}
	}
	return {
		'buf': buf,
		's1': s1,
		's2': s2,
		'off': off
	};
}

/**
* Runs a reference-order fixture with A and B stored in a given layout (A's unread triangle and storage outside B NaN).
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'reversed'` or `'general'`
* @param {Function} fcn - kernel with the `strided` signature
* @returns {Array<number>} the printed columns of the result, column-major, interleaved
*/
function roRun( tc, layout, fcn ) {
	let cols;
	let jj;
	let p;
	let i;
	let j;
	const st = {
		'seed': tc.seed
	};
	const K = ( tc.side === 'L' ) ? tc.M : tc.N;
	const A = roFill( 2 * tc.lda * K, st );
	const B = roFill( 2 * tc.ldb * tc.N, st );
	if ( tc.zeros >= 1 ) {
		roZap( A, tc.seed );
		roZap( B, tc.seed + 1 );
	}
	if ( tc.zeros >= 2 ) {
		for ( p = ( tc.zeros === 3 ) ? B.length / 2 : 0; p < B.length; p++ ) {
			B[ p ] *= Math.pow( 2.0, -1073 );
		}
	}
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B0, tc.name + ': generated B' );
	}
	const sa = roStore( A, tc.lda, K, K, layout, function keepA( r, c ) {
		if ( r === c ) {
			return tc.diag === 'N';
		}
		return ( tc.uplo === 'U' ) ? ( r < c ) : ( r > c );
	});
	const sb = roStore( B, tc.ldb, tc.M, tc.N, layout, function keepB() {
		return true;
	});
	fcn( RO_SIDE[ tc.side ], RO_UPLO[ tc.uplo ], RO_TRANS[ tc.transa ], RO_DIAG[ tc.diag ], tc.M, tc.N, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( sa.buf.buffer ), sa.s1, sa.s2, sa.off, new Complex128Array( sb.buf.buffer ), sb.s1, sb.s2, sb.off ); // eslint-disable-line max-len
	cols = [];
	for ( j = 0; j < tc.N; j++ ) {
		cols.push( j );
	}
	if ( tc.nedge > 0 ) {
		cols = cols.slice( 0, tc.nedge ).concat( cols.slice( tc.N - tc.nedge ) );
	}
	const out = [];
	for ( jj = 0; jj < cols.length; jj++ ) {
		j = cols[ jj ];
		for ( i = 0; i < tc.M; i++ ) {
			p = 2 * ( sb.off + ( i * sb.s1 ) + ( j * sb.s2 ) );
			out.push( sb.buf[ p ], sb.buf[ p + 1 ] );
		}
	}
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = 2 * ( sb.off + ( i * sb.s1 ) + ( j * sb.s2 ) );
			sb.buf[ p ] = NaN;
			sb.buf[ p + 1 ] = NaN;
		}
	}
	for ( p = 0; p < sb.buf.length; p++ ) {
		assert.ok( Number.isNaN( sb.buf[ p ] ), tc.name + ' ' + layout + ': B storage outside the matrix is untouched' ); // eslint-disable-line max-len
	}
	return out;
}

/**
* Asserts that the reference-order fixtures of one side give gfortran's bits in every layout.
*
* @private
* @param {string} side - `'L'` or `'R'`
*/
function roCheck( side ) {
	let tc;
	let n = 0;
	for ( tc of RO_CASES ) {
		if ( tc.side !== side ) {
			continue;
		}
		n += 1;
		assertBits( roRun( tc, 'col', strided ), tc.B, tc.name + ' column-major' );
		assertBits( roRun( tc, 'row', strided ), tc.B, tc.name + ' row-major' );
		assertBits( roRun( tc, 'reversed', strided ), tc.B, tc.name + ' row-major, rows reversed' );
		assertBits( roRun( tc, 'general', strided ), tc.B, tc.name + ' general strides' );
	}
	assert.ok( n >= 16, 'loaded the reference-order fixtures' );
}

test( 'ztrmm: side = left matches reference BLAS bit for bit in every layout', function t() {
	roCheck( 'L' );
});

test( 'ztrmm: side = right matches reference BLAS bit for bit in every layout', function t() {
	roCheck( 'R' );
});
