/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import zlahefRk from './../lib/strided.js';
import zhetrs3 from './../../zhetrs_3/lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlahef_rk_signed_zeros_upper from './fixtures/zlahef_rk_signed_zeros_upper.json' with { type: 'json' };
import zlahef_rk_signed_zeros_lower from './fixtures/zlahef_rk_signed_zeros_lower.json' with { type: 'json' };
import zlahef_rk_signed_zeros_tiny_upper from './fixtures/zlahef_rk_signed_zeros_tiny_upper.json' with { type: 'json' };
import zlahef_rk_signed_zeros_tiny_lower from './fixtures/zlahef_rk_signed_zeros_tiny_lower.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zlahef_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
* Asserts that two arrays agree normwise (error relative to the largest expected magnitude).
*
* @private
* @param {ArrayLikeObject} actual - actual value
* @param {ArrayLikeObject} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, format( '%s: length mismatch', msg ) );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		// Normwise: rounding-level entries are not bit-exact under the JS summation order (tickets 0133, 0145).
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, format( '%s[%d]: expected %s, got %s', msg, i, expected[ i ], actual[ i ] ) );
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
* Returns the interleaved data of a 6x6 Hermitian matrix with a tiny diagonal and large off-diagonal entries, which forces rook-pivot searches ending in 2x2 pivots with row interchanges.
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
				im = 0.0;
			} else {
				a = Math.max( i, j );
				b = Math.min( i, j );
				re = ( ( ( ( a * 7 ) + ( b * 3 ) + 1 ) % 11 ) - 5 ) / 5;
				im = ( ( ( a + ( 2 * b ) ) % 5 ) - 2 ) / 7;
					im = ( i < j ) ? -im : im;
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

	res = zlahefRk( uplo, N, N, kbOut, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, W, 1, N, 0 );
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
	zhetrs3( uplo, N, 1, A, 1, N, 0, E, 1, 0, ipiv, 1, 0, B, 1, N, 0 );
	for ( i = 0; i < N; i++ ) {
		assertClose( bv[ 2 * i ], i + 1, 1e-12, format( 'x[%d].re', i ) );
		assertClose( bv[ ( 2 * i ) + 1 ], 0.5 * i, 1e-12, format( 'x[%d].im', i ) );
	}
}


// TESTS //

test( 'zlahef_rk: lower_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'lower_6x6_nb3' );
	const A = buildMatrix( 6, [
		[ 0, 0, 0.01, 0.0 ],
		[ 1, 0, 5.0, -1.0 ],
		[ 1, 1, 0.02, 0.0 ],
		[ 2, 0, 1.0, 1.0 ],
		[ 2, 1, 2.0, -1.0 ],
		[ 2, 2, 8.0, 0.0 ],
		[ 3, 0, 0.5, -0.5 ],
		[ 3, 1, 1.0, 1.0 ],
		[ 3, 2, 3.0, 0.0 ],
		[ 3, 3, 7.0, 0.0 ],
		[ 4, 0, 2.0, 0.0 ],
		[ 4, 1, 1.5, -0.5 ],
		[ 4, 2, 0.0, 2.0 ],
		[ 4, 3, 1.0, 0.5 ],
		[ 4, 4, 6.0, 0.0 ],
		[ 5, 0, 1.0, -1.0 ],
		[ 5, 1, 0.0, -3.0 ],
		[ 5, 2, 1.0, 0.0 ],
		[ 5, 3, 2.0, -2.0 ],
		[ 5, 4, 0.5, 1.0 ],
		[ 5, 5, 5.0, 0.0 ]
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const e = new Complex128Array( 6 );
	const result = zlahefRk( 'lower', 6, 3, kb, A, 1, 6, 0, e, 1, 0, IPIV, 1, 0, W, 1, 6, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlahef_rk: upper_6x6_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'upper_6x6_nb3' );
	const A = buildMatrix( 6, [
		[ 0, 0, 0.01, 0.0 ],
		[ 0, 1, 5.0, 1.0 ],
		[ 1, 1, 0.02, 0.0 ],
		[ 0, 2, 1.0, -1.0 ],
		[ 1, 2, 2.0, 1.0 ],
		[ 2, 2, 8.0, 0.0 ],
		[ 0, 3, 0.5, 0.5 ],
		[ 1, 3, 1.0, -1.0 ],
		[ 2, 3, 3.0, 0.0 ],
		[ 3, 3, 7.0, 0.0 ],
		[ 0, 4, 2.0, 0.0 ],
		[ 1, 4, 1.5, 0.5 ],
		[ 2, 4, 0.0, -2.0 ],
		[ 3, 4, 1.0, -0.5 ],
		[ 4, 4, 6.0, 0.0 ],
		[ 0, 5, 1.0, 1.0 ],
		[ 1, 5, 0.0, 3.0 ],
		[ 2, 5, 1.0, 0.0 ],
		[ 3, 5, 2.0, 2.0 ],
		[ 4, 5, 0.5, -1.0 ],
		[ 5, 5, 5.0, 0.0 ]
	]);
	const IPIV = new Int32Array( 6 );
	const W = new Complex128Array( 6 * 3 );
	const e = new Complex128Array( 6 );
	const result = zlahefRk( 'upper', 6, 3, kb, A, 1, 6, 0, e, 1, 0, IPIV, 1, 0, W, 1, 6, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlahef_rk: lower_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'lower_4x4_full_nb8' );
	const A = buildMatrix( 4, [
		[ 0, 0, 4.0, 0.0 ],
		[ 1, 0, 1.0, 0.5 ],
		[ 1, 1, 3.0, 0.0 ],
		[ 2, 0, 2.0, -1.0 ],
		[ 2, 1, 0.5, -0.2 ],
		[ 2, 2, 5.0, 0.0 ],
		[ 3, 0, 0.5, 0.1 ],
		[ 3, 1, 1.0, 0.3 ],
		[ 3, 2, 0.2, -0.4 ],
		[ 3, 3, 6.0, 0.0 ]
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const e = new Complex128Array( 4 );
	const result = zlahefRk( 'lower', 4, 8, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlahef_rk: upper_4x4_full_nb8', function t() {
	const kb = new Int32Array( 1 );

	const tc = findCase( 'upper_4x4_full_nb8' );
	const A = buildMatrix( 4, [
		[ 0, 0, 4.0, 0.0 ],
		[ 0, 1, 1.0, -0.5 ],
		[ 1, 1, 3.0, 0.0 ],
		[ 0, 2, 2.0, 1.0 ],
		[ 1, 2, 0.5, 0.2 ],
		[ 2, 2, 5.0, 0.0 ],
		[ 0, 3, 0.5, -0.1 ],
		[ 1, 3, 1.0, -0.3 ],
		[ 2, 3, 0.2, 0.4 ],
		[ 3, 3, 6.0, 0.0 ]
	]);
	const IPIV = new Int32Array( 4 );
	const W = new Complex128Array( 4 * 8 );
	const e = new Complex128Array( 4 );
	const result = zlahefRk( 'upper', 4, 8, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	assertArrayClose( Av, tc.A, 1e-12, 'A' );
	assertArrayClose( Ev, tc.e, 1e-12, 'e' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zlahef_rk: upper 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'upper' );
});

test( 'zlahef_rk: lower 6x6 full panel with rook 2x2 interchanges solves A*x = b', function t() {
	checkRookSolve( 'lower' );
});


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zlahef_rk: the trailing update passes the reference\'s -CONE = (-1, -0), so the zero update of a -0 entry gives +0 as in the reference (ticket 0147)', function t() {
	const tc = findCase( 'negcone_lower_3x3_nb2' );
	const kb = new Int32Array( 1 );
	const IPIV = new Int32Array( 3 );
	const W = new Complex128Array( 6 );
	const A = new Complex128Array( 9 );
	const e = new Complex128Array( 3 );
	const av = reinterpret( A, 0 );
	av[ 8 ] = -0.25; // A(2,2)
	av[ 10 ] = 0.1875; // A(3,2)
	av[ 11 ] = 0.25;
	av[ 16 ] = -0.0; // A(3,3)
	av[ 17 ] = 1.0;
	const info = zlahefRk( 'lower', 3, 2, kb, A, 1, 3, 0, e, 1, 0, IPIV, 1, 0, W, 1, 3, 0 );
	assert.deepStrictEqual( Array.from( av ), tc.A, 'A, signed zeros included' );
	assert.deepStrictEqual( Array.from( reinterpret( e, 0 ) ), tc.e, 'e' );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
});


// COMPLEX DIVISION (ticket 0143) //

/**
* Returns the small-diagonal LCG Hermitian matrix of the Fortran test's `lcg_scaled_case` (column-major, dense), every entry times `s`.
*
* @private
* @param {integer} n - matrix order
* @param {number} s - scale (a power of two)
* @returns {Complex128Array} matrix
*/
function lcgScaled( n, s ) {
	const A = new Float64Array( 2 * n * n );
	let re;
	let im;
	let x = 1;
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			x = ( x * 16807 ) % 2147483647;
			re = ( x / 2147483647 ) - 0.5;
			x = ( x * 16807 ) % 2147483647;
			im = ( x / 2147483647 ) - 0.5;
			if ( i === j ) {
				A[ 2 * ( ( j * n ) + i ) ] = re * 1e-3 * s;
			} else {
				A[ 2 * ( ( j * n ) + i ) ] = re * s;
				A[ ( 2 * ( ( j * n ) + i ) ) + 1 ] = im * s;
				A[ 2 * ( ( i * n ) + j ) ] = re * s;
				A[ ( 2 * ( ( i * n ) + j ) ) + 1 ] = -im * s;
			}
		}
	}
	return new Complex128Array( A.buffer );
}

// The scale 2^-550 makes D21's squared modulus underflow, 2^550 overflow. Every operation follows the reference's order, so the result is bit for bit the reference's.
for ( const [ name, s ] of [ [ 'lower_12_nb12_tiny', Math.pow( 2, -550 ) ], [ 'upper_12_nb12_tiny', Math.pow( 2, -550 ) ], [ 'lower_12_nb12_huge', Math.pow( 2, 550 ) ], [ 'upper_12_nb12_huge', Math.pow( 2, 550 ) ] ] ) {
	test( 'zlahef_rk: ' + name + ' divides by D21 as the reference does, without underflow or overflow (ticket 0143)', function t() {
		const tc = findCase( name );
		const uplo = ( name.startsWith( 'upper' ) ) ? 'upper' : 'lower';
		const A = lcgScaled( tc.n, s );
		const kb = new Int32Array( 1 );
		const IPIV = new Int32Array( tc.n );
		const W = new Complex128Array( tc.n * tc.nb );
		const e = new Complex128Array( tc.n );
		const info = zlahefRk( uplo, tc.n, tc.nb, kb, A, 1, tc.n, 0, e, 1, 0, IPIV, 1, 0, W, 1, tc.n, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.strictEqual( kb[ 0 ], tc.kb, 'kb' );
		assert.deepStrictEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
		assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A, bit for bit' );
		assert.deepStrictEqual( Array.from( reinterpret( e, 0 ) ), tc.e, 'e, bit for bit' );
	});
}


// SIGNED ZEROS (ticket 0152) //

// Inputs of the signed-zero cases in test/fortran/test_zlahef_rk.f90: the upper triangle by columns, as ( re, im ) pairs.
const SZ_UPPER = [ -0.3, 0.0, -3.0, -0.0, 2.0, 0.0, 1.5, 0.0, -0.5, -0.0, -0.05, 0.0, -2.0, 0.0, -1.0, -0.0, 4.0, -0.0, -0.1, 0.0 ];
const SZ_LOWER = [ -0.1, 0.0, 4.0, -0.0, -0.05, 0.0, -1.0, -0.0, -0.5, -0.0, 2.0, 0.0, -2.0, 0.0, 1.5, 0.0, -3.0, -0.0, -0.3, 0.0 ];
const SZ_TINY_UPPER = [ 1e-310, 0.0, -5e-311, -0.0, 2e-310, 0.0 ];
const SZ_TINY_LOWER = [ 1e-310, 0.0, -5e-311, 0.0, 2e-310, 0.0 ];

/**
* Returns the column-major Hermitian matrix whose upper triangle, by columns, is `upper`; the lower triangle is its conjugate.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array} upper - upper triangle as ( re, im ) pairs
* @returns {Float64Array} interleaved matrix
*/
function hermitian( N, upper ) {
	let out;
	let p;
	let i;
	let j;
	out = new Float64Array( 2 * N * N );
	p = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ 2 * ( i + ( j * N ) ) ] = upper[ p ];
			out[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = upper[ p + 1 ];
			if ( i < j ) {
				out[ 2 * ( j + ( i * N ) ) ] = upper[ p ];
				out[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -upper[ p + 1 ];
			}
			p += 2;
		}
	}
	return out;
}

test( 'zlahefRk: matches the reference on signed zeros with 2-by-2 pivots (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	let e;
	A = new Complex128Array( hermitian( 4, SZ_UPPER ) );
	IPIV = new Int32Array( 4 );
	e = new Complex128Array( 4 );
	W = new Complex128Array( 16 );
	kb = new Int32Array( 1 );
	info = zlahefRk( 'upper', 4, 4, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.equal( info, zlahef_rk_signed_zeros_upper.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rk_signed_zeros_upper.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zlahef_rk_signed_zeros_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rk_signed_zeros_upper.a, 'a' );
	assertReference( reinterpret( e, 0 ), zlahef_rk_signed_zeros_upper.e, 'e' );
});

test( 'zlahefRk: matches the reference on signed zeros with 2-by-2 pivots (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	let e;
	A = new Complex128Array( hermitian( 4, SZ_LOWER ) );
	IPIV = new Int32Array( 4 );
	e = new Complex128Array( 4 );
	W = new Complex128Array( 16 );
	kb = new Int32Array( 1 );
	info = zlahefRk( 'lower', 4, 4, kb, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0, W, 1, 4, 0 );
	assert.equal( info, zlahef_rk_signed_zeros_lower.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rk_signed_zeros_lower.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zlahef_rk_signed_zeros_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rk_signed_zeros_lower.a, 'a' );
	assertReference( reinterpret( e, 0 ), zlahef_rk_signed_zeros_lower.e, 'e' );
});

test( 'zlahefRk: matches the reference with a diagonal pivot below the safe minimum (upper, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	let e;
	A = new Complex128Array( hermitian( 2, SZ_TINY_UPPER ) );
	IPIV = new Int32Array( 2 );
	e = new Complex128Array( 2 );
	W = new Complex128Array( 4 );
	kb = new Int32Array( 1 );
	info = zlahefRk( 'upper', 2, 2, kb, A, 1, 2, 0, e, 1, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.equal( info, zlahef_rk_signed_zeros_tiny_upper.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rk_signed_zeros_tiny_upper.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zlahef_rk_signed_zeros_tiny_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rk_signed_zeros_tiny_upper.a, 'a' );
	assertReference( reinterpret( e, 0 ), zlahef_rk_signed_zeros_tiny_upper.e, 'e' );
});

test( 'zlahefRk: matches the reference with a diagonal pivot below the safe minimum (lower, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let kb;
	let A;
	let W;
	let e;
	A = new Complex128Array( hermitian( 2, SZ_TINY_LOWER ) );
	IPIV = new Int32Array( 2 );
	e = new Complex128Array( 2 );
	W = new Complex128Array( 4 );
	kb = new Int32Array( 1 );
	info = zlahefRk( 'lower', 2, 2, kb, A, 1, 2, 0, e, 1, 0, IPIV, 1, 0, W, 1, 2, 0 );
	assert.equal( info, zlahef_rk_signed_zeros_tiny_lower.info, 'info' );
	assert.equal( kb[ 0 ], zlahef_rk_signed_zeros_tiny_lower.kb, 'kb' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zlahef_rk_signed_zeros_tiny_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zlahef_rk_signed_zeros_tiny_lower.a, 'a' );
	assertReference( reinterpret( e, 0 ), zlahef_rk_signed_zeros_tiny_lower.e, 'e' );
});
