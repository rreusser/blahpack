/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import dsymm from './../lib/strided.js';

// FIXTURES //

import left_upper_basic from './fixtures/left_upper_basic.json' with { type: 'json' };
import left_lower_basic from './fixtures/left_lower_basic.json' with { type: 'json' };
import right_upper_basic from './fixtures/right_upper_basic.json' with { type: 'json' };
import right_lower_basic from './fixtures/right_lower_basic.json' with { type: 'json' };
import alpha_beta_scaling from './fixtures/alpha_beta_scaling.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import left_lower_nonzero_beta from './fixtures/left_lower_nonzero_beta.json' with { type: 'json' };
import right_upper_nonzero_beta from './fixtures/right_upper_nonzero_beta.json' with { type: 'json' };
import reforder_ll_300x5_beta0 from './fixtures/reforder_ll_300x5_beta0.json' with { type: 'json' };
import reforder_ll_517x5 from './fixtures/reforder_ll_517x5.json' with { type: 'json' };
import reforder_ll_5x3 from './fixtures/reforder_ll_5x3.json' with { type: 'json' };
import reforder_ll_6x5 from './fixtures/reforder_ll_6x5.json' with { type: 'json' };
import reforder_ll_6x70_beta0 from './fixtures/reforder_ll_6x70_beta0.json' with { type: 'json' };
import reforder_ll_7x6_beta0 from './fixtures/reforder_ll_7x6_beta0.json' with { type: 'json' };
import reforder_lu_133x5_beta0 from './fixtures/reforder_lu_133x5_beta0.json' with { type: 'json' };
import reforder_lu_261x4_beta1 from './fixtures/reforder_lu_261x4_beta1.json' with { type: 'json' };
import reforder_lu_2x6_beta0 from './fixtures/reforder_lu_2x6_beta0.json' with { type: 'json' };
import reforder_lu_300x6 from './fixtures/reforder_lu_300x6.json' with { type: 'json' };
import reforder_lu_3x5 from './fixtures/reforder_lu_3x5.json' with { type: 'json' };
import reforder_lu_7x6 from './fixtures/reforder_lu_7x6.json' with { type: 'json' };
import reforder_lu_9x70 from './fixtures/reforder_lu_9x70.json' with { type: 'json' };
import reforder_lu_9x9_beta1 from './fixtures/reforder_lu_9x9_beta1.json' with { type: 'json' };
import reforder_rl_133x9_beta1 from './fixtures/reforder_rl_133x9_beta1.json' with { type: 'json' };
import reforder_rl_3x5 from './fixtures/reforder_rl_3x5.json' with { type: 'json' };
import reforder_rl_5x257_beta0 from './fixtures/reforder_rl_5x257_beta0.json' with { type: 'json' };
import reforder_rl_5x300_beta0 from './fixtures/reforder_rl_5x300_beta0.json' with { type: 'json' };
import reforder_rl_5x517 from './fixtures/reforder_rl_5x517.json' with { type: 'json' };
import reforder_rl_5x6 from './fixtures/reforder_rl_5x6.json' with { type: 'json' };
import reforder_rl_6x2_beta0 from './fixtures/reforder_rl_6x2_beta0.json' with { type: 'json' };
import reforder_rl_6x70_beta0 from './fixtures/reforder_rl_6x70_beta0.json' with { type: 'json' };
import reforder_rl_6x7_beta0 from './fixtures/reforder_rl_6x7_beta0.json' with { type: 'json' };
import reforder_ru_130x7 from './fixtures/reforder_ru_130x7.json' with { type: 'json' };
import reforder_ru_133x6 from './fixtures/reforder_ru_133x6.json' with { type: 'json' };
import reforder_ru_4x261_beta1 from './fixtures/reforder_ru_4x261_beta1.json' with { type: 'json' };
import reforder_ru_5x3 from './fixtures/reforder_ru_5x3.json' with { type: 'json' };
import reforder_ru_6x257 from './fixtures/reforder_ru_6x257.json' with { type: 'json' };
import reforder_ru_6x300 from './fixtures/reforder_ru_6x300.json' with { type: 'json' };
import reforder_ru_6x7 from './fixtures/reforder_ru_6x7.json' with { type: 'json' };
import reforder_ru_7x70 from './fixtures/reforder_ru_7x70.json' with { type: 'json' };
import reforder_ru_9x9_beta1 from './fixtures/reforder_ru_9x9_beta1.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that an array equals the expected values exactly.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'dsymm: left_upper_basic', function t() {
	const tc = left_upper_basic;

	// A is 3x3 symmetric (upper stored), col-major
	const A = new Float64Array([
		2.0,
		0.0,
		0.0, // col 1 (only A(1,1)=2 matters for upper)
		1.0,
		4.0,
		0.0, // col 2 (A(1,2)=1, A(2,2)=4)
		3.0,
		2.0,
		5.0  // col 3 (A(1,3)=3, A(2,3)=2, A(3,3)=5)
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0, // col 1
		4.0,
		5.0,
		6.0  // col 2
	]);
	const C = new Float64Array( 6 );

	dsymm( 'left', 'upper', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: left_lower_basic', function t() {
	const tc = left_lower_basic;

	// Same symmetric matrix, lower stored
	const A = new Float64Array([
		2.0,
		1.0,
		3.0, // col 1 (A(1,1)=2, A(2,1)=1, A(3,1)=3)
		0.0,
		4.0,
		2.0, // col 2 (A(2,2)=4, A(3,2)=2)
		0.0,
		0.0,
		5.0  // col 3 (A(3,3)=5)
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const C = new Float64Array( 6 );

	dsymm( 'left', 'lower', 3, 2, 1.0, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: right_upper_basic', function t() {
	const tc = right_upper_basic;

	// A is 3x3 symmetric (upper), B is 2x3, C is 2x3
	const A = new Float64Array([
		2.0,
		0.0,
		0.0,
		1.0,
		4.0,
		0.0,
		3.0,
		2.0,
		5.0
	]);
	const B = new Float64Array([
		1.0,
		2.0, // col 1
		3.0,
		4.0, // col 2
		5.0,
		6.0  // col 3
	]);
	const C = new Float64Array( 6 );

	dsymm( 'right', 'upper', 2, 3, 1.0, A, 1, 3, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: right_lower_basic', function t() {
	const tc = right_lower_basic;
	const A = new Float64Array([
		2.0,
		1.0,
		3.0,
		0.0,
		4.0,
		2.0,
		0.0,
		0.0,
		5.0
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const C = new Float64Array( 6 );

	dsymm( 'right', 'lower', 2, 3, 1.0, A, 1, 3, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: alpha_beta_scaling', function t() {
	const tc = alpha_beta_scaling;
	const A = new Float64Array([
		2.0,
		0.0,
		0.0,
		1.0,
		4.0,
		0.0,
		3.0,
		2.0,
		5.0
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const C = new Float64Array([
		1.0,
		1.0,
		1.0,
		1.0,
		1.0,
		1.0
	]);

	dsymm( 'left', 'upper', 3, 2, 2.0, A, 1, 3, 0, B, 1, 3, 0, 3.0, C, 1, 3, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( 9 );
	const B = new Float64Array( 4 );
	const C = new Float64Array([ 1.0, 2.0, 3.0, 4.0 ]);

	dsymm( 'left', 'upper', 2, 2, 0.0, A, 1, 2, 0, B, 1, 2, 0, 2.0, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: m_zero', function t() {
	const tc = m_zero;
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const C = new Float64Array([ 99.0 ]);

	dsymm( 'left', 'upper', 0, 2, 1.0, A, 1, 1, 0, B, 1, 1, 0, 0.0, C, 1, 1, 0 );
	assert.equal( C[ 0 ], tc.C1, 'C1' );
});

test( 'dsymm: n_zero', function t() {
	const tc = n_zero;
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	const C = new Float64Array([ 99.0 ]);

	dsymm( 'left', 'upper', 2, 0, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assert.equal( C[ 0 ], tc.C1, 'C1' );
});

test( 'dsymm: scalar', function t() {
	const tc = scalar;
	const A = new Float64Array([ 3.0 ]);
	const B = new Float64Array([ 5.0 ]);
	const C = new Float64Array( 1 );

	dsymm( 'left', 'upper', 1, 1, 2.0, A, 1, 1, 0, B, 1, 1, 0, 0.0, C, 1, 1, 0 );
	assert.equal( C[ 0 ], tc.C1, 'C1' );
});

test( 'dsymm: beta_zero', function t() {
	const tc = beta_zero;

	// A = I (2x2), B = [2 4; 3 5]
	const A = new Float64Array([ 1.0, 0.0, 0.0, 1.0 ]);
	const B = new Float64Array([ 2.0, 3.0, 4.0, 5.0 ]);
	const C = new Float64Array([ 999.0, 999.0, 999.0, 999.0 ]);

	dsymm( 'left', 'lower', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: alpha_zero_beta_zero (zeros C)', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	const C = new Float64Array([ 99.0, 88.0, 77.0, 66.0 ]);

	dsymm( 'left', 'upper', 2, 2, 0.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: left_lower_nonzero_beta', function t() {
	const tc = left_lower_nonzero_beta;
	const A = new Float64Array([
		2.0,
		1.0,
		3.0,
		0.0,
		4.0,
		2.0,
		0.0,
		0.0,
		5.0
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const C = new Float64Array([
		1.0,
		1.0,
		1.0,
		1.0,
		1.0,
		1.0
	]);

	dsymm( 'left', 'lower', 3, 2, 2.0, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

test( 'dsymm: right_upper_nonzero_beta', function t() {
	const tc = right_upper_nonzero_beta;
	const A = new Float64Array([
		2.0,
		0.0,
		0.0,
		1.0,
		4.0,
		0.0,
		3.0,
		2.0,
		5.0
	]);
	const B = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);
	const C = new Float64Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0
	]);

	dsymm( 'right', 'upper', 2, 3, 1.0, A, 1, 3, 0, B, 1, 2, 0, 0.5, C, 1, 2, 0 );
	assertArrayEqual( toArray( C ), tc.C, 'C' );
});

// The tiled kernel is only reached at sizes above the 4x4 tile. These cases
// exercise the full tiles and the leftover rows and columns in every side x
// uplo x layout combination, against the reference loops (the same order of
// operations, so the results agree bit for bit).

/**
* Computes the symmetric matrix-matrix product with the reference loops (dsymm.f).
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {number} alpha - scalar
* @param {Float64Array} A - symmetric matrix (only `uplo` triangle referenced)
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @param {Float64Array} B - input matrix
* @param {integer} sb1 - stride of the first dimension of B
* @param {integer} sb2 - stride of the second dimension of B
* @param {number} beta - scalar
* @param {Float64Array} C - input matrix
* @param {integer} sc1 - stride of the first dimension of C
* @param {integer} sc2 - stride of the second dimension of C
* @returns {Float64Array} result, in the same storage as C
*/
function refSymm( side, uplo, M, N, alpha, A, sa1, sa2, B, sb1, sb2, beta, C, sc1, sc2 ) { // eslint-disable-line max-params, max-len
	let temp1, temp2, lo, hi, i, j, k, q;
	const a = ( r, c ) => A[ ( r * sa1 ) + ( c * sa2 ) ];
	const b = ( r, c ) => B[ ( r * sb1 ) + ( c * sb2 ) ];
	const ci = ( r, c ) => ( r * sc1 ) + ( c * sc2 );
	const out = new Float64Array( C );
	if ( side === 'left' ) {
		for ( j = 0; j < N; j++ ) {
			for ( q = 0; q < M; q++ ) {
				// Upper: I = 1..M, K = 1..I-1; lower: I = M..1, K = I+1..M:
				i = ( uplo === 'upper' ) ? q : M - 1 - q;
				lo = ( uplo === 'upper' ) ? 0 : i + 1;
				hi = ( uplo === 'upper' ) ? i : M;
				temp1 = alpha * b( i, j );
				temp2 = 0.0;
				for ( k = lo; k < hi; k++ ) {
					out[ ci( k, j ) ] += temp1 * a( k, i );
					temp2 += b( k, j ) * a( k, i );
				}
				if ( beta === 0.0 ) {
					out[ ci( i, j ) ] = ( temp1 * a( i, i ) ) + ( alpha * temp2 );
				} else {
					out[ ci( i, j ) ] = ( beta * out[ ci( i, j ) ] ) + ( temp1 * a( i, i ) ) + ( alpha * temp2 ); // eslint-disable-line max-len
				}
			}
		}
		return out;
	}
	for ( j = 0; j < N; j++ ) {
		temp1 = alpha * a( j, j );
		for ( i = 0; i < M; i++ ) {
			out[ ci( i, j ) ] = ( beta === 0.0 ) ? temp1 * b( i, j ) : ( beta * out[ ci( i, j ) ] ) + ( temp1 * b( i, j ) ); // eslint-disable-line max-len
		}
		for ( k = 0; k < N; k++ ) {
			if ( k !== j ) {
				temp1 = alpha * ( ( ( uplo === 'upper' ) === ( k < j ) ) ? a( k, j ) : a( j, k ) );
				for ( i = 0; i < M; i++ ) {
					out[ ci( i, j ) ] += temp1 * b( i, k );
				}
			}
		}
	}
	return out;
}

test( 'strided: tiled paths, all side x uplo x layout, tiles + remainders', function t() {
	let expected, layout, shape, side, uplo, msg, sa1, sa2, sb1, sb2, sc1, sc2;
	let ka, M, N, A, B, C, beta, i, s, u, w, q, z;
	const sides = [ 'left', 'right' ];
	const uplos = [ 'upper', 'lower' ];
	const layouts = [ 'col', 'row' ];

	// 12x12 gives whole tiles; 9x7 forces row and column remainders:
	const shapes = [ [ 12, 12 ], [ 9, 7 ] ];

	// beta = 0 and beta != 0 take different store paths in the tiled kernel:
	const betas = [ 0.0, 0.3 ];

	for ( s = 0; s < sides.length; s++ ) {
		for ( u = 0; u < uplos.length; u++ ) {
			for ( w = 0; w < layouts.length; w++ ) {
				for ( q = 0; q < shapes.length; q++ ) {
				  for ( z = 0; z < betas.length; z++ ) {
					beta = betas[ z ];
					side = sides[ s ];
					uplo = uplos[ u ];
					layout = layouts[ w ];
					shape = shapes[ q ];
					M = shape[ 0 ];
					N = shape[ 1 ];
					ka = ( side === 'left' ) ? M : N;

					sa1 = ( layout === 'col' ) ? 1 : ka;
					sa2 = ( layout === 'col' ) ? ka : 1;
					sb1 = ( layout === 'col' ) ? 1 : N;
					sb2 = ( layout === 'col' ) ? M : 1;
					sc1 = sb1;
					sc2 = sb2;

					A = new Float64Array( ka * ka );
					for ( i = 0; i < ka * ka; i++ ) {
						A[ i ] = Math.sin( i + 1.0 );
					}
					B = new Float64Array( M * N );
					for ( i = 0; i < M * N; i++ ) {
						B[ i ] = Math.cos( i + 0.5 );
					}
					C = new Float64Array( M * N );
					for ( i = 0; i < M * N; i++ ) {
						C[ i ] = 0.25 * Math.sin( ( 2.0 * i ) + 1.0 );
					}
					expected = refSymm( side, uplo, M, N, 0.7, A, sa1, sa2, B, sb1, sb2, beta, C, sc1, sc2 ); // eslint-disable-line max-len
					dsymm( side, uplo, M, N, 0.7, A, sa1, sa2, 0, B, sb1, sb2, 0, beta, C, sc1, sc2, 0 ); // eslint-disable-line max-len
					msg = side + '/' + uplo + '/' + layout + ' ' + M + 'x' + N + ' beta=' + beta; // eslint-disable-line max-len
					assertArrayEqual( C, expected, msg );
				  }
				}
			}
		}
	}
});

test( 'strided: K-panel cache blocking (K > KC)', function t() {
	let expected, uplo, side, beta, msg, sa1, sa2, sb1, sb2, ka, A, B, C, M, N;
	let i, s, u, z;
	const sides = [ 'left', 'right' ];
	const uplos = [ 'upper', 'lower' ];

	// The kernel blocks the K loop at KC = 256, so the symmetric operand must
	// exceed 256 for a second panel to exist; only then do the diagonal
	// clamps in the packing helper engage. Keep the other dimension small so
	// the reference loops stay cheap.
	for ( s = 0; s < sides.length; s++ ) {
		for ( u = 0; u < uplos.length; u++ ) {
			side = sides[ s ];
			uplo = uplos[ u ];
			M = ( side === 'left' ) ? 300 : 5;
			N = ( side === 'left' ) ? 5 : 300;
			ka = ( side === 'left' ) ? M : N;

			sa1 = 1;
			sa2 = ka;
			sb1 = 1;
			sb2 = M;

			A = new Float64Array( ka * ka );
			for ( i = 0; i < ka * ka; i++ ) {
				A[ i ] = Math.sin( i + 1.0 );
			}
			B = new Float64Array( M * N );
			for ( i = 0; i < M * N; i++ ) {
				B[ i ] = Math.cos( i + 0.5 );
			}
			C = new Float64Array( M * N );
			for ( i = 0; i < M * N; i++ ) {
				C[ i ] = 0.5;
			}
			for ( z = 0; z < 2; z++ ) {
				beta = ( z === 0 ) ? 0.3 : 0.0;
				for ( i = 0; i < M * N; i++ ) {
					C[ i ] = 0.5;
				}
				expected = refSymm( side, uplo, M, N, 0.7, A, sa1, sa2, B, sb1, sb2, beta, C, sb1, sb2 ); // eslint-disable-line max-len
				dsymm( side, uplo, M, N, 0.7, A, sa1, sa2, 0, B, sb1, sb2, 0, beta, C, sb1, sb2, 0 ); // eslint-disable-line max-len
				msg = side + '/' + uplo + ' K=' + ka + ' beta=' + beta;
				assertArrayEqual( C, expected, msg );
			}
		}
	}
});


test( 'dsymm: writes only the M x N elements of C, not its padding', function t() {
	const shapes = [ [ 2, 3 ], [ 3, 2 ], [ 6, 7 ], [ 7, 6 ] ];
	const alphas = [ 0.0, 0.7 ];
	const betas = [ 0.5, 0.0 ];
	let side, msg, ka, M, N, A, B, C, i, j, q, s, u, w, z;
	for ( s = 0; s < 2; s++ ) {
		side = ( s === 0 ) ? 'left' : 'right';
		for ( u = 0; u < 2; u++ ) {
			for ( q = 0; q < shapes.length; q++ ) {
				M = shapes[ q ][ 0 ];
				N = shapes[ q ][ 1 ];
				ka = ( s === 0 ) ? M : N;

				// Every matrix has a padding row and column (finite values, so a stray write shows):
				A = new Float64Array( ( ka + 1 ) * ( ka + 1 ) );
				for ( i = 0; i < A.length; i++ ) {
					A[ i ] = Math.sin( i + 1.0 );
				}
				B = new Float64Array( ( M + 1 ) * ( N + 1 ) );
				for ( i = 0; i < B.length; i++ ) {
					B[ i ] = Math.cos( i + 0.5 );
				}
				for ( w = 0; w < alphas.length; w++ ) {
					for ( z = 0; z < betas.length; z++ ) {
						msg = side + '/' + u + ' ' + M + 'x' + N + ' alpha=' + alphas[ w ] + ' beta=' + betas[ z ]; // eslint-disable-line max-len
						C = new Float64Array( ( M + 1 ) * ( N + 1 ) ).fill( 7.0 );
						dsymm( side, ( u === 0 ) ? 'upper' : 'lower', M, N, alphas[ w ], A, 1, ka + 1, 0, B, 1, M + 1, 0, betas[ z ], C, 1, M + 1, 0 ); // eslint-disable-line max-len
						for ( j = 0; j <= N; j++ ) {
							assert.equal( C[ M + ( j * ( M + 1 ) ) ], 7.0, msg + ': padding row' );
						}
						for ( i = 0; i <= M; i++ ) {
							assert.equal( C[ i + ( N * ( M + 1 ) ) ], 7.0, msg + ': padding column' );
						}
					}
				}
			}
		}
	}
});

// Reference order (ticket 0133): every layout of the same logical matrices gives gfortran's bits.

var SIDE = {
	'L': 'left',
	'R': 'right'
};
var UPLO = {
	'U': 'upper',
	'L': 'lower'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30).
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @returns {Float64Array} filled array
*/
function fill( n, st ) {
	const out = new Float64Array( n );
	let s, u, k;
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
* Copies a column-major matrix (leading dimension `ld`) into new NaN-poisoned storage of a given layout.
*
* @private
* @param {Float64Array} src - column-major source
* @param {PositiveInteger} ld - leading dimension of `src`
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Object} `{ buf, s1, s2, off }`
*/
function store( src, ld, rows, cols, layout ) {
	let off, s1, s2, i, j;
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
	const buf = new Float64Array( off + 1 + ( Math.abs( s1 ) * rows ) + ( Math.abs( s2 ) * cols ) ).fill( NaN ); // eslint-disable-line max-len
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			buf[ off + ( i * s1 ) + ( j * s2 ) ] = src[ i + ( j * ld ) ];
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
* Runs a reference-order fixture with A, B and C stored in a given layout (unused slots NaN, which must stay NaN in C).
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'reversed'` or `'general'`
* @returns {Array<number>} the M x N result, column-major
*/
function runReference( tc, layout ) {
	let p, i, j;
	const st = {
		'seed': tc.seed
	};
	const ka = ( tc.side === 'L' ) ? tc.M : tc.N;
	const A = fill( tc.lda * ka, st );
	const B = fill( tc.ldb * tc.N, st );
	const C0 = fill( tc.ldc * tc.N, st );
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B, tc.name + ': generated B' );
		assertReference( C0, tc.C0, tc.name + ': generated C0' );
	}

	// A is stored whole (both triangles set); only the `uplo` triangle may be read:
	const sa = store( A, tc.lda, ka, ka, layout );
	const sb = store( B, tc.ldb, tc.M, tc.N, layout );
	const sc = store( C0, tc.ldc, tc.M, tc.N, layout );
	dsymm( SIDE[ tc.side ], UPLO[ tc.uplo ], tc.M, tc.N, fromHex( tc.alpha[ 0 ] ), sa.buf, sa.s1, sa.s2, sa.off, sb.buf, sb.s1, sb.s2, sb.off, fromHex( tc.beta[ 0 ] ), sc.buf, sc.s1, sc.s2, sc.off ); // eslint-disable-line max-len
	const out = [];
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = sc.off + ( i * sc.s1 ) + ( j * sc.s2 );
			out.push( sc.buf[ p ] );
			sc.buf[ p ] = NaN;
		}
	}
	for ( p = 0; p < sc.buf.length; p++ ) {
		assert.ok( Number.isNaN( sc.buf[ p ] ), tc.name + ' ' + layout + ': C storage outside the matrix is untouched' ); // eslint-disable-line max-len
	}
	return out;
}

/**
* Asserts that reference-order fixtures give gfortran's bits in every layout.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	let tc, k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		assertReference( runReference( tc, 'col' ), tc.C, tc.name + ' column-major' );
		assertReference( runReference( tc, 'row' ), tc.C, tc.name + ' row-major' );
		assertReference( runReference( tc, 'reversed' ), tc.C, tc.name + ' row-major, rows reversed' ); // eslint-disable-line max-len
		assertReference( runReference( tc, 'general' ), tc.C, tc.name + ' general strides' );
	}
}

test( 'dsymm: side = left, uplo = upper matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_lu_133x5_beta0, reforder_lu_261x4_beta1, reforder_lu_2x6_beta0, reforder_lu_300x6, reforder_lu_3x5, reforder_lu_7x6, reforder_lu_9x70, reforder_lu_9x9_beta1 ] ); // eslint-disable-line max-len
});

test( 'dsymm: side = left, uplo = lower matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_ll_300x5_beta0, reforder_ll_517x5, reforder_ll_5x3, reforder_ll_6x5, reforder_ll_6x70_beta0, reforder_ll_7x6_beta0 ] ); // eslint-disable-line max-len
});

test( 'dsymm: side = right, uplo = upper matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_ru_130x7, reforder_ru_133x6, reforder_ru_4x261_beta1, reforder_ru_5x3, reforder_ru_6x257, reforder_ru_6x300, reforder_ru_6x7, reforder_ru_7x70, reforder_ru_9x9_beta1 ] ); // eslint-disable-line max-len
});

test( 'dsymm: side = right, uplo = lower matches reference BLAS bit for bit in every layout', function t() { // eslint-disable-line max-len
	checkLayouts( [ reforder_rl_133x9_beta1, reforder_rl_3x5, reforder_rl_5x257_beta0, reforder_rl_5x300_beta0, reforder_rl_5x517, reforder_rl_5x6, reforder_rl_6x2_beta0, reforder_rl_6x70_beta0, reforder_rl_6x7_beta0 ] ); // eslint-disable-line max-len
});
