/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import { format } from '../../../util.js';
import dlasyfRk from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };
import dsytrs3 from './../../dsytrs_3/lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'dlasyf_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
}

/**
* Asserts that two arrays agree normwise (each error relative to the largest magnitude in the array).
*
* @private
* @param {ArrayLikeObject} actual - actual value
* @param {ArrayLikeObject} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale, i;
	assert.equal( actual.length, expected.length, format( '%s: length mismatch', msg ) );
	// Normwise: only the array's scale can judge small entries (ticket 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, format( '%s[%d]: expected %s, got %s', msg, i, expected[ i ], actual[ i ] ) ); // eslint-disable-line max-len
	}
}

/**
* Converts Fortran 1-based IPIV with negative 2x2 encoding to JS 0-based IPIV using bitwise NOT convention.
*
* @private
* @param {ArrayLikeObject} fipiv - Fortran IPIV values
* @returns {Array} JS IPIV values
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else if ( fipiv[ i ] < 0 ) {
			out.push( fipiv[ i ] );
		} else {
			out.push( 0 );
		}
	}
	return out;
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

/**
* Returns a fixture by name.
*
* @private
* @param {string} name - case name
* @throws {Error} must be a known fixture
* @returns {Object} fixture record
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}


/**
* Returns a 6x6 symmetric matrix with a tiny diagonal and large off-diagonal entries, which forces rook-pivot searches ending in 2x2 pivots with row interchanges.
*
* @private
* @returns {Float64Array} column-major matrix data
*/
function rookMatrix() {
	const out = new Float64Array( 36 );
	let a;
	let b;
	let i;
	let j;
	for ( j = 0; j < 6; j++ ) {
		for ( i = 0; i < 6; i++ ) {
			if ( i === j ) {
				out[ i + ( j * 6 ) ] = 0.01 * ( i + 1 );
			} else {
				a = Math.max( i, j );
				b = Math.min( i, j );
				out[ i + ( j * 6 ) ] = ( ( ( ( a * 7 ) + ( b * 3 ) + 1 ) % 11 ) - 5 ) / 5;
			}
		}
	}
	return out;
}

/**
* Factors the full 6x6 rook matrix with a single panel (`nb = N`), solves `A*x = b` for a known `x`, and checks the solution and that a 2x2 pivot with a row interchange occurred.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
*/
function checkRookSolve( uplo ) {
	const kbOut = new Int32Array( 1 );
	const full = rookMatrix();
	const ipiv = new Int32Array( 6 );
	const N = 6;
	const A = new Float64Array( full );
	const E = new Float64Array( N );
	const W = new Float64Array( N * N );
	const B = new Float64Array( N );
	let swapped;
	let res;
	let i;
	let j;

	res = dlasyfRk( uplo, N, N, kbOut, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, W, 1, N, 0 );
	assert.equal( res, 0, 'info' );
	assert.equal( kbOut[ 0 ], N, 'kb' );
	swapped = false;
	for ( i = 0; i < N; i++ ) {
		if ( ipiv[ i ] < 0 && ~ipiv[ i ] !== i ) {
			swapped = true;
		}
	}
	assert.ok( swapped, 'a 2x2 pivot with an interchange occurred' );

	// b = A*x with x(i) = i+1
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			B[ i ] += full[ i + ( j * N ) ] * ( j + 1 );
		}
	}
	dsytrs3( uplo, N, 1, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, B, 1, N, 0 );
	for ( i = 0; i < N; i++ ) {
		assertClose( B[ i ], i + 1, 1e-12, format( 'x[%d]', i ) );
	}
}


// TESTS //

test( 'dlasyf_rk: 6x6_lower_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '6x6_lower_nb3' );
	const A = new Float64Array( 36 );
	A[ 0 ] = 2;
	A[ 1 ] = -1;
	A[ 3 ] = 1;
	A[ 7 ] = 3;
	A[ 8 ] = -1;
	A[ 10 ] = 1;
	A[ 14 ] = 2;
	A[ 15 ] = -1;
	A[ 17 ] = 1;
	A[ 21 ] = 4;
	A[ 22 ] = -1;
	A[ 28 ] = 3;
	A[ 29 ] = -1;
	A[ 35 ] = 2;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 18 );
	const E = new Float64Array( 6 );
	const result = dlasyfRk( 'lower', 6, 3, kb, A, 1, 6, 0, E, 1, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: 6x6_upper_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '6x6_upper_nb3' );
	const A = new Float64Array( 36 );
	A[ 0 ] = 2;
	A[ 6 ] = -1;
	A[ 7 ] = 3;
	A[ 13 ] = -1;
	A[ 14 ] = 2;
	A[ 18 ] = 1;
	A[ 21 ] = 4;
	A[ 25 ] = 1;
	A[ 27 ] = -1;
	A[ 28 ] = 3;
	A[ 32 ] = 1;
	A[ 34 ] = -1;
	A[ 35 ] = 2;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 18 );
	const E = new Float64Array( 6 );
	const result = dlasyfRk( 'upper', 6, 3, kb, A, 1, 6, 0, E, 1, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: 6x6_indef_lower_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '6x6_indef_lower_nb3' );
	const A = new Float64Array( 36 );
	A[ 0 ] = 0;
	A[ 1 ] = 3;
	A[ 2 ] = 1;
	A[ 3 ] = 2;
	A[ 5 ] = 1;
	A[ 7 ] = 0;
	A[ 8 ] = 2;
	A[ 9 ] = 1;
	A[ 10 ] = 3;
	A[ 14 ] = 0;
	A[ 15 ] = 1;
	A[ 16 ] = 2;
	A[ 17 ] = 3;
	A[ 21 ] = 5;
	A[ 22 ] = 1;
	A[ 23 ] = 2;
	A[ 28 ] = 0;
	A[ 29 ] = 1;
	A[ 35 ] = 0;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 18 );
	const E = new Float64Array( 6 );
	const result = dlasyfRk( 'lower', 6, 3, kb, A, 1, 6, 0, E, 1, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: 6x6_indef_upper_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '6x6_indef_upper_nb3' );
	const A = new Float64Array( 36 );
	A[ 0 ] = 0;
	A[ 6 ] = 3;
	A[ 7 ] = 0;
	A[ 12 ] = 1;
	A[ 13 ] = 2;
	A[ 14 ] = 0;
	A[ 18 ] = 2;
	A[ 19 ] = 1;
	A[ 20 ] = 1;
	A[ 21 ] = 5;
	A[ 24 ] = 0;
	A[ 25 ] = 3;
	A[ 26 ] = 2;
	A[ 27 ] = 1;
	A[ 28 ] = 0;
	A[ 30 ] = 1;
	A[ 31 ] = 0;
	A[ 32 ] = 3;
	A[ 33 ] = 2;
	A[ 34 ] = 1;
	A[ 35 ] = 0;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 18 );
	const E = new Float64Array( 6 );
	const result = dlasyfRk( 'upper', 6, 3, kb, A, 1, 6, 0, E, 1, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: 4x4_lower_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '4x4_lower_full_nb8' );
	const A = new Float64Array( 16 );
	A[ 0 ] = 4;
	A[ 1 ] = 1;
	A[ 2 ] = 2;
	A[ 3 ] = 0.5;
	A[ 5 ] = 3;
	A[ 6 ] = 0.5;
	A[ 7 ] = 1;
	A[ 10 ] = 5;
	A[ 11 ] = 0.2;
	A[ 15 ] = 6;
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 32 );
	const E = new Float64Array( 4 );
	const result = dlasyfRk( 'lower', 4, 8, kb, A, 1, 4, 0, E, 1, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: 4x4_upper_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( '4x4_upper_full_nb8' );
	const A = new Float64Array( 16 );
	A[ 0 ] = 4;
	A[ 4 ] = 1;
	A[ 5 ] = 3;
	A[ 8 ] = 2;
	A[ 9 ] = 0.5;
	A[ 10 ] = 5;
	A[ 12 ] = 0.5;
	A[ 13 ] = 1;
	A[ 14 ] = 0.2;
	A[ 15 ] = 6;
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 32 );
	const E = new Float64Array( 4 );
	const result = dlasyfRk( 'upper', 4, 8, kb, A, 1, 4, 0, E, 1, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assert.deepStrictEqual( Array.from( A ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( E ), tc.e, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf_rk: upper 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'upper' );
});

test( 'dlasyf_rk: lower 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'lower' );
});


// HEAVY ROOK PIVOTING (ticket 0102) //

/**
* Returns an N-by-N symmetric matrix, `a_ij = sin((i+1)(j+1)+i+j)` (0-based `i`, `j`), whose rook-pivot searches take many 2x2 pivots with `p != k`.
*
* @private
* @param {NonNegativeInteger} N - order
* @returns {Float64Array} column-major matrix
*/
function pivotMatrix( N ) {
	const A = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ i + ( j * N ) ] = Math.sin( ( ( i + 1 ) * ( j + 1 ) ) + i + j );
		}
	}
	return A;
}

/**
* Runs one 40x40, NB = 32 panel on the heavy-pivoting matrix and compares it with the reference fixture.
*
* ## Notes
*
* -   `pivotMatrix` builds the input with `Math.sin`, which differs in the last bit from gfortran's SIN (ticket 0162) for 79 of the 1600 entries, so the factor differs from the reference's in the last bits and is compared normwise. Given the reference's exact input, the panel matches the reference bit for bit.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
*/
function checkPivot40( uplo ) {
	const tc = findCase( uplo + '_40x40_pivot40_nb32' );
	const kb = new Int32Array( 1 );
	const N = 40;
	const A = pivotMatrix( N );
	const IPIV = new Int32Array( N );
	const W = new Float64Array( N * 32 );
	const e = new Float64Array( N );
	const info = dlasyfRk( uplo, N, 32, kb, A, 1, N, 0, e, 1, 0, IPIV, 1, 0, W, 1, N, 0 );
	assertArrayClose( A, tc.a, 1e-12, 'a' );
	assertArrayClose( e, tc.e, 1e-12, 'e' );
	assert.equal( info, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
}

test( 'dlasyf_rk: upper 40x40 nb=32 with heavy rook pivoting (2x2 pivots with p != k) matches the reference', function t() {
	checkPivot40( 'upper' );
});

test( 'dlasyf_rk: lower 40x40 nb=32 with heavy rook pivoting (2x2 pivots with p != k) matches the reference', function t() {
	checkPivot40( 'lower' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L', N up to 12 with LDA =
// N or more and NB = 2, 3, 4 or more than N, symmetric matrices from eleven
// families (diagonally dominant, zero diagonal, tiny diagonal, log-spread
// off-diagonals so the rook search loops, one row/column of large entries
// first, in the middle or last, one zero row/column, log-uniform, small
// integers with exact ties, every entry below SFMIN, log-uniform around SFMIN,
// rank one), plus cases found by mutating base.js, with the reference outputs
// A, E, IPIV, KB and INFO (`test/fortran/test_dlasyf_rk.f90`; the reference
// starts E as NaN and IPIV as 77777, which the entries a panel leaves alone
// keep). Each case runs three times: column-major with the reference's LDA, the
// unused triangle, the rows past N, E, W (N x NB) and IPIV poisoned, and a
// distinct poison value in every slot outside the arrays; the outputs must
// match the reference bit for bit and every outside slot must keep its value.
// Then A and W with row strides of 2 and 3, padded column strides, strided E
// and IPIV and nonzero offsets, then A and W row-major (column strides of 2,
// row strides past the row), each of which must agree with the first run bit
// for bit; there the unused triangle holds finite poison instead of NaN, so a
// stray write through it shows.

const SENTINEL = 4.9896007738368e+291; // 2^969
const TWO_M20 = 9.5367431640625e-7; // 2^-20
const IPIV_POISON = 77776; // 0-based form of the reference's 77777

/**
* Returns a battery case's number, or a NaN, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Returns the poison for slot `idx`: a distinct multiple of 2^969, exact for every index used here.
*
* @private
* @param {NonNegativeInteger} idx - slot index
* @returns {number} poison
*/
function sentinel( idx ) {
	return SENTINEL * ( 1.0 + ( idx * TWO_M20 ) );
}

/**
* Tests whether `(i,j)` lies in the referenced triangle.
*
* @private
* @param {string} uplo - `'U'` or `'L'`
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
* @returns {boolean} boolean
*/
function inTri( uplo, i, j ) {
	return ( uplo === 'U' ) ? ( i <= j ) : ( i >= j );
}

/**
* Asserts that every slot of `X` not in `used` still holds its poison.
*
* @private
* @param {Float64Array} X - buffer
* @param {Set} used - indices of the array's own slots
* @param {string} msg - message
*/
function assertOutside( X, used, msg ) {
	let idx;
	for ( idx = 0; idx < X.length; idx++ ) {
		if ( !used.has( idx ) ) {
			assert.ok( X[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' was written' );
		}
	}
}

/**
* Runs one battery case in a given layout and returns its outputs, asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`sA1`, `sA2`, `oA`, `sW1`, `sW2`, `oW`, `sE`, `oE`, `sP`, `oP`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major, `e`, `ipiv`, `kb`, `info`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const NB = tc.nb;
	const A = new Float64Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const W = new Float64Array( lay.oW + ( lay.sW1 * N ) + ( lay.sW2 * NB ) + lay.pad );
	const E = new Float64Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const kb = new Int32Array([ -1 ]);
	const out = {
		'A': [],
		'e': [],
		'ipiv': []
	};
	const inA = new Set();
	const inW = new Set();
	const inE = new Set();
	let idx;
	let i;
	let j;
	for ( idx = 0; idx < A.length; idx++ ) {
		A[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < W.length; idx++ ) {
		W[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < E.length; idx++ ) {
		E[ idx ] = sentinel( idx );
	}
	P.fill( -1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			inA.add( idx );
			if ( inTri( tc.uplo, i, j ) ) {
				A[ idx ] = num( tc.A0[ i + ( j * tc.lda ) ] );
			} else {
				A[ idx ] = ( lay.nanTri ) ? NaN : -sentinel( idx );
			}
		}
		idx = lay.oE + ( j * lay.sE );
		inE.add( idx );
		E[ idx ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	for ( j = 0; j < NB; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oW + ( i * lay.sW1 ) + ( j * lay.sW2 );
			inW.add( idx );
			W[ idx ] = NaN;
		}
	}
	out.info = dlasyfRk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, NB, kb, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP, W, lay.sW1, lay.sW2, lay.oW ); // eslint-disable-line max-len
	out.kb = kb[ 0 ];
	assertOutside( A, inA, msg + ': A' );
	assertOutside( W, inW, msg + ': W' );
	assertOutside( E, inE, msg + ': E' );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
				out.A.push( A[ idx ] );
			} else {
				assert.ok( A[ idx ] === -sentinel( idx ), msg + ': unused triangle slot ' + idx + ' was written' );
				out.A.push( NaN );
			}
		}
		out.e.push( E[ lay.oE + ( j * lay.sE ) ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], -1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'dlasyf_rk: reference battery (A, E, IPIV, KB, INFO; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sA1': 1,
		'sA2': 0,
		'oA': 0,
		'sW1': 1,
		'sW2': 0,
		'oW': 0,
		'sE': 1,
		'oE': 0,
		'sP': 1,
		'oP': 0,
		'pad': 3,
		'nanTri': true
	};
	const strided = {
		'sA1': 2,
		'sA2': 0,
		'oA': 5,
		'sW1': 3,
		'sW2': 0,
		'oW': 4,
		'sE': 2,
		'oE': 1,
		'sP': 3,
		'oP': 2,
		'pad': 2,
		'nanTri': false
	};
	const rowMajor = {
		'sA1': 0,
		'sA2': 2,
		'oA': 3,
		'sW1': 0,
		'sW2': 2,
		'oW': 1,
		'sE': 1,
		'oE': 0,
		'sP': 1,
		'oP': 0,
		'pad': 2,
		'nanTri': false
	};
	let expectedE;
	let expected;
	let other;
	let base;
	let tc;
	let i;
	let j;
	let k;
	assert.ok( battery.length > 0, 'battery is not empty' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sA2 = tc.lda;
		unit.sW2 = tc.N;
		strided.sA2 = ( 2 * tc.N ) + 5;
		strided.sW2 = ( 3 * tc.N ) + 2;
		rowMajor.sA1 = ( 2 * tc.N ) + 5;
		rowMajor.sW1 = ( 2 * tc.nb ) + 1;
		base = runBattery( tc, unit, tc.name );
		expected = [];
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.N; i++ ) {
				expected.push( ( inTri( tc.uplo, i, j ) ) ? num( tc.A[ i + ( j * tc.lda ) ] ) : NaN );
			}
		}
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.kb, tc.kb, tc.name + ': kb' );
		assert.deepStrictEqual( base.ipiv, convertIPIV( tc.ipiv ), tc.name + ': IPIV' );
		expectedE = tc.e.map( num );
		assert.deepStrictEqual( base.e, expectedE, tc.name + ': E' );
		assert.deepStrictEqual( base.A, expected, tc.name + ': A' );
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
		other = runBattery( tc, rowMajor, tc.name + ': row-major' );
		assert.deepStrictEqual( other, base, tc.name + ': row-major layout agrees' );
	}
});
