/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import zlasyfRk from './../lib/strided.js';
import zsytrs3 from './../../zsytrs_3/lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zlasyf_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {ArrayLikeObject} actual - actual value
* @param {ArrayLikeObject} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, format( '%s: length mismatch', msg ) );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, format( '%s[%d]', msg, i ) );
	}
}

/**
* Converts Fortran 1-based IPIV with negative 2x2 encoding to JS 0-based IPIV.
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
* Builds a Complex128Array from an (i, j, re, im) entry list (column-major, leading dimension n).
*
* @private
* @param {integer} n - matrix order
* @param {Array} entries - list of [i, j, re, im] entries
* @returns {Complex128Array} matrix
*/
function buildMatrix( n, entries ) {
	let idx, im, re, i, j, t;
	const arr = new Complex128Array( n * n );
	const view = reinterpret( arr, 0 );
	for ( t = 0; t < entries.length; t++ ) {
		i = entries[ t ][ 0 ];
		j = entries[ t ][ 1 ];
		re = entries[ t ][ 2 ];
		im = entries[ t ][ 3 ];
		idx = 2 * ( i + ( j * n ) );
		view[ idx ] = re;
		view[ idx + 1 ] = im;
	}
	return arr;
}


/**
* Returns the interleaved data of a 6x6 symmetric matrix with a tiny diagonal and large off-diagonal entries, which forces rook-pivot searches ending in 2x2 pivots with row interchanges.
*
* @private
* @returns {Float64Array} column-major interleaved matrix data
*/
function rookMatrix() {
	const out = new Float64Array( 72 );
	let re;
	let im;
	let a;
	let b;
	let i;
	let j;
	for ( j = 0; j < 6; j++ ) {
		for ( i = 0; i < 6; i++ ) {
			if ( i === j ) {
				re = 0.01 * ( i + 1 );
				im = 0.02;
			} else {
				a = Math.max( i, j );
				b = Math.min( i, j );
				re = ( ( ( ( a * 7 ) + ( b * 3 ) + 1 ) % 11 ) - 5 ) / 5;
				im = ( ( ( a + ( 2 * b ) ) % 5 ) - 2 ) / 7;
			}
			out[ 2 * ( i + ( j * 6 ) ) ] = re;
			out[ ( 2 * ( i + ( j * 6 ) ) ) + 1 ] = im;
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
	const A = new Complex128Array( full.slice() );
	const E = new Complex128Array( N );
	const W = new Complex128Array( N * N );
	const B = new Complex128Array( N );
	const bv = reinterpret( B, 0 );
	let swapped;
	let res;
	let sr;
	let si;
	let xr;
	let xi;
	let i;
	let j;
	let q;

	res = zlasyfRk( uplo, N, N, kbOut, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, W, 1, N, 0 );
	assert.equal( res, 0, 'info' );
	assert.equal( kbOut[ 0 ], N, 'kb' );
	swapped = false;
	for ( i = 0; i < N; i++ ) {
		if ( ipiv[ i ] < 0 && ~ipiv[ i ] !== i ) {
			swapped = true;
		}
	}
	assert.ok( swapped, 'a 2x2 pivot with an interchange occurred' );

	// b = A*x with x(i) = (i+1) + 0.5*i*j
	for ( i = 0; i < N; i++ ) {
		sr = 0.0;
		si = 0.0;
		for ( j = 0; j < N; j++ ) {
			q = 2 * ( i + ( j * N ) );
			xr = j + 1;
			xi = 0.5 * j;
			sr += ( full[ q ] * xr ) - ( full[ q + 1 ] * xi );
			si += ( full[ q ] * xi ) + ( full[ q + 1 ] * xr );
		}
		bv[ 2 * i ] = sr;
		bv[ ( 2 * i ) + 1 ] = si;
	}
	zsytrs3( uplo, N, 1, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, B, 1, N, 0 );
	for ( i = 0; i < N; i++ ) {
		assertClose( bv[ 2 * i ], i + 1, 1e-12, format( 'x[%d].re', i ) );
		assertClose( bv[ ( 2 * i ) + 1 ], 0.5 * i, 1e-12, format( 'x[%d].im', i ) );
	}
}


// TESTS //

test( 'zlasyf_rk: lower_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'lower_6x6_nb3' );
	const A = buildMatrix( 6, [
		[ 0, 0, 0.01, 0.01 ],
		[ 1, 0, 5.0, -1.0 ],
		[ 1, 1, 0.02, -0.02 ],
		[ 2, 0, 1.0, 1.0 ],
		[ 2, 1, 2.0, -1.0 ],
		[ 2, 2, 8.0, 0.5 ],
		[ 3, 0, 0.5, -0.5 ],
		[ 3, 1, 1.0, 1.0 ],
		[ 3, 2, 3.0, 0.3 ],
		[ 3, 3, 7.0, -0.2 ],
		[ 4, 0, 2.0, 0.2 ],
		[ 4, 1, 1.5, -0.5 ],
		[ 4, 2, 0.0, 2.0 ],
		[ 4, 3, 1.0, 0.5 ],
		[ 4, 4, 6.0, 0.1 ],
		[ 5, 0, 1.0, -1.0 ],
		[ 5, 1, 0.0, -3.0 ],
		[ 5, 2, 1.0, 0.4 ],
		[ 5, 3, 2.0, -2.0 ],
		[ 5, 4, 0.5, 1.0 ],
		[ 5, 5, 5.0, 0.3 ]
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const e = new Complex128Array( 6 );
	const result = zlasyfRk( 'lower', 6, 3, kb, A, 1, 6, 0, e, 1, 0, IPIV, 1, 0, W, 1, 6, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlasyf_rk: upper_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'upper_6x6_nb3' );
	const A = buildMatrix( 6, [
		[ 0, 0, 0.01, 0.01 ],
		[ 0, 1, 5.0, -1.0 ],
		[ 1, 1, 0.02, -0.02 ],
		[ 0, 2, 1.0, 1.0 ],
		[ 1, 2, 2.0, -1.0 ],
		[ 2, 2, 8.0, 0.5 ],
		[ 0, 3, 0.5, -0.5 ],
		[ 1, 3, 1.0, 1.0 ],
		[ 2, 3, 3.0, 0.3 ],
		[ 3, 3, 7.0, -0.2 ],
		[ 0, 4, 2.0, 0.2 ],
		[ 1, 4, 1.5, -0.5 ],
		[ 2, 4, 0.0, 2.0 ],
		[ 3, 4, 1.0, 0.5 ],
		[ 4, 4, 6.0, 0.1 ],
		[ 0, 5, 1.0, -1.0 ],
		[ 1, 5, 0.0, -3.0 ],
		[ 2, 5, 1.0, 0.4 ],
		[ 3, 5, 2.0, -2.0 ],
		[ 4, 5, 0.5, 1.0 ],
		[ 5, 5, 5.0, 0.3 ]
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const e = new Complex128Array( 6 );
	const result = zlasyfRk( 'upper', 6, 3, kb, A, 1, 6, 0, e, 1, 0, IPIV, 1, 0, W, 1, 6, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlasyf_rk: lower_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'lower_4x4_full_nb8' );
	const A = buildMatrix( 4, [
		[ 0, 0, 4.0, 0.2 ],
		[ 1, 0, 1.0, 0.5 ],
		[ 1, 1, 3.0, -0.1 ],
		[ 2, 0, 2.0, -1.0 ],
		[ 2, 1, 0.5, -0.2 ],
		[ 2, 2, 5.0, 0.3 ],
		[ 3, 0, 0.5, 0.1 ],
		[ 3, 1, 1.0, 0.3 ],
		[ 3, 2, 0.2, -0.4 ],
		[ 3, 3, 6.0, -0.25 ]
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const e = new Complex128Array( 4 );
	const result = zlasyfRk( 'lower', 4, 8, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlasyf_rk: upper_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'upper_4x4_full_nb8' );
	const A = buildMatrix( 4, [
		[ 0, 0, 4.0, 0.2 ],
		[ 0, 1, 1.0, 0.5 ],
		[ 1, 1, 3.0, -0.1 ],
		[ 0, 2, 2.0, -1.0 ],
		[ 1, 2, 0.5, -0.2 ],
		[ 2, 2, 5.0, 0.3 ],
		[ 0, 3, 0.5, 0.1 ],
		[ 1, 3, 1.0, 0.3 ],
		[ 2, 3, 0.2, -0.4 ],
		[ 3, 3, 6.0, -0.25 ]
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const e = new Complex128Array( 4 );
	const result = zlasyfRk( 'upper', 4, 8, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlasyf_rk: upper 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'upper' );
});

test( 'zlasyf_rk: lower 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'lower' );
});


// HEAVY ROOK PIVOTING (ticket 0102) //

/**
* Returns an N-by-N complex symmetric matrix, `a_ij = sin((i+1)(j+1)+i+j) + i*cos((i+1)(j+1)-i-j)` (0-based `i`, `j`), whose rook-pivot searches take many 2x2 pivots with `p != k`.
*
* @private
* @param {NonNegativeInteger} N - order
* @returns {Complex128Array} column-major matrix
*/
function pivotMatrix( N ) {
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			v[ 2 * ( i + ( j * N ) ) ] = Math.sin( ( ( i + 1 ) * ( j + 1 ) ) + i + j );
			v[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = Math.cos( ( ( i + 1 ) * ( j + 1 ) ) - i - j );
		}
	}
	return A;
}

/**
* Runs one 40x40, NB = 32 panel on the heavy-pivoting matrix and compares it with the reference fixture.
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
	const W = new Complex128Array( N * 32 );
	const e = new Complex128Array( N );
	const info = zlasyfRk( uplo, N, 32, kb, A, 1, N, 0, e, 1, 0, IPIV, 1, 0, W, 1, N, 0 );
	assertArrayClose( reinterpret( A, 0 ), tc.A, 1e-12, 'A' );
	assertArrayClose( reinterpret( e, 0 ), tc.e, 1e-12, 'e' );
	assert.equal( info, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
}

test( 'zlasyf_rk: upper 40x40 nb=32 with heavy rook pivoting (2x2 pivots with p != k) matches the reference', function t() {
	checkPivot40( 'upper' );
});

test( 'zlasyf_rk: lower 40x40 nb=32 with heavy rook pivoting (2x2 pivots with p != k) matches the reference', function t() {
	checkPivot40( 'lower' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L', N up to 12 with LDA =
// N or more and NB = 2, 3, 4 or more than N, complex symmetric matrices
// (random modulus and phase) from thirteen families (diagonally dominant, zero
// diagonal, tiny diagonal, log-spread off-diagonals so the rook search loops,
// one row/column of large entries first, in the middle or last, one zero
// row/column, log-uniform, small Gaussian integers with exact ties in CABS1
// between different re/im splits, every entry below SFMIN, log-uniform around
// SFMIN, rank one, a tiny diagonal with huge off-diagonals, log-uniform over
// 1e-300..1e300), plus cases found by mutating base.js, with the reference
// outputs A, E, IPIV, KB and INFO (`test/fortran/test_zlasyf_rk.f90`; A0, A and
// E as re/im pairs; the reference starts E as NaN and IPIV as 77777, which the
// entries a panel leaves alone keep). Each case runs three times: column-major with
// the reference's LDA, the unused triangle, the rows past N, E, W (N x NB) and
// IPIV poisoned, and a distinct poison value in every slot outside the arrays;
// the outputs must match the reference bit for bit and every outside slot must
// keep its value. Then A and W with row strides of 2 and 3, padded column
// strides, strided E and IPIV and nonzero offsets, then A and W row-major
// (column strides of 2, row strides past the row), each of which must agree
// with the first run bit for bit; there the unused triangle holds finite poison
// instead of NaN, so a stray write through it shows.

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
* Returns the poison for Float64 slot `idx`: a distinct power-of-two multiple of 2^969, exact for every index used here.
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
* Asserts that every Float64 slot of `X` outside `used` kept its poison.
*
* @private
* @param {Float64Array} X - Float64 view
* @param {Set} used - slots the routine may write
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
* Runs one battery case in a given layout and returns its outputs (re/im pairs), asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout in complex elements (`sA1`, `sA2`, `oA`, `sW1`, `sW2`, `oW`, `sE`, `oE`, `sP`, `oP`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major re/im pairs, `e`, `ipiv`, `kb`, `info`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const NB = tc.nb;
	const A = new Complex128Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const W = new Complex128Array( lay.oW + ( lay.sW1 * N ) + ( lay.sW2 * NB ) + lay.pad );
	const E = new Complex128Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const Av = reinterpret( A, 0 );
	const Wv = reinterpret( W, 0 );
	const Ev = reinterpret( E, 0 );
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
	let c;
	for ( idx = 0; idx < Av.length; idx++ ) {
		Av[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < Wv.length; idx++ ) {
		Wv[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < Ev.length; idx++ ) {
		Ev[ idx ] = sentinel( idx );
	}
	P.fill( -1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				inA.add( idx + c );
				if ( inTri( tc.uplo, i, j ) ) {
					Av[ idx + c ] = num( tc.A0[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] );
				} else {
					Av[ idx + c ] = ( lay.nanTri ) ? NaN : -sentinel( idx + c );
				}
			}
		}
		idx = 2 * ( lay.oE + ( j * lay.sE ) );
		inE.add( idx );
		inE.add( idx + 1 );
		Ev[ idx ] = NaN;
		Ev[ idx + 1 ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	for ( j = 0; j < NB; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oW + ( i * lay.sW1 ) + ( j * lay.sW2 ) );
			inW.add( idx );
			inW.add( idx + 1 );
			Wv[ idx ] = NaN;
			Wv[ idx + 1 ] = NaN;
		}
	}
	out.info = zlasyfRk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, NB, kb, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP, W, lay.sW1, lay.sW2, lay.oW ); // eslint-disable-line max-len
	out.kb = kb[ 0 ];
	assertOutside( Av, inA, msg + ': A' );
	assertOutside( Wv, inW, msg + ': W' );
	assertOutside( Ev, inE, msg + ': E' );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
					out.A.push( Av[ idx + c ] );
				} else {
					assert.ok( Av[ idx + c ] === -sentinel( idx + c ), msg + ': unused triangle slot ' + ( idx + c ) + ' was written' );
					out.A.push( NaN );
				}
			}
		}
		idx = 2 * ( lay.oE + ( j * lay.sE ) );
		out.e.push( Ev[ idx ] );
		out.e.push( Ev[ idx + 1 ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], -1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'zlasyf_rk: reference battery (A, E, IPIV, KB, INFO; poisoned storage; sentinels; layout invariance)', function t() {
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
	let expected;
	let other;
	let base;
	let tc;
	let i;
	let j;
	let k;
	let c;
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
				for ( c = 0; c < 2; c++ ) {
					expected.push( ( inTri( tc.uplo, i, j ) ) ? num( tc.A[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] ) : NaN );
				}
			}
		}
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.kb, tc.kb, tc.name + ': kb' );
		assert.deepStrictEqual( base.ipiv, convertIPIV( tc.ipiv ), tc.name + ': IPIV' );
		assert.deepStrictEqual( base.e, tc.e.map( num ), tc.name + ': E' );
		assert.deepStrictEqual( base.A, expected, tc.name + ': A' );
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
		other = runBattery( tc, rowMajor, tc.name + ': row-major' );
		assert.deepStrictEqual( other, base, tc.name + ': row-major layout agrees' );
	}
});
