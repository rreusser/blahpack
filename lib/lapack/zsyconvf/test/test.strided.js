/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import fs from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsyconvf from './../lib/strided.js';
import base from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const raw = fs.readFileSync( path.join( fixtureDir, 'zsyconvf.jsonl' ), 'utf8' );
const lines = raw.trim().split( '\n' );
const fixture = lines.map( parseLine );

/**
* Parses one JSON line.
*
* @private
* @param {string} line - JSON line
* @returns {Object} parsed object
*/
function parseLine( line ) {
	return JSON.parse( line );
}


// FUNCTIONS //

/**
* Finds a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Asserts that two scalars are within a relative tolerance.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise close.
*
* @private
* @param {ArrayLike} actual - actual array
* @param {ArrayLike} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts Fortran 1-based IPIV to JS 0-based IPIV.
* Positive values: subtract 1. Negative values: preserved (Fortran `-p`
* equals JS `~(p-1)`, same numeric value).
*
* @private
* @param {Array} ipivFortran - Fortran 1-based IPIV array
* @returns {Int32Array} 0-based IPIV
*/
function convertIPIV( ipivFortran ) {
	const out = new Int32Array( ipivFortran.length );
	let i;
	for ( i = 0; i < ipivFortran.length; i++ ) {
		if ( ipivFortran[ i ] >= 0 ) {
			out[ i ] = ipivFortran[ i ] - 1;
		} else {
			out[ i ] = ipivFortran[ i ];
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {Collection} arr - input array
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
* Asserts that a JS (0-based) IPIV matches a Fortran (1-based) IPIV fixture.
*
* @private
* @param {Int32Array} jsIPIV - JS 0-based IPIV
* @param {Array} fortranIPIV - Fortran 1-based IPIV
* @param {string} msg - assertion message
*/
function assertIPIVEq( jsIPIV, fortranIPIV, msg ) {
	const expected = convertIPIV( fortranIPIV );
	let i;
	assert.equal( jsIPIV.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < jsIPIV.length; i++ ) {
		assert.equal( jsIPIV[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}


// TESTS //

/**
* Helper that runs the convert path on a fixture case and asserts the result.
*
* @private
* @param {string} uplo - uplo string
* @param {Object} tc - fixture case
* @param {NonNegativeInteger} N - matrix order
*/
function runConvert( uplo, tc, N ) {

	const A = new Complex128Array( tc.a_factored );
	const IPIV = convertIPIV( tc.ipiv_trf );
	const E = new Complex128Array( N );
	const info = zsyconvf( uplo, 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a_converted, 1e-14, 'a_converted' );
	assertArrayClose( toArray( reinterpret( E, 0 ) ), tc.e, 1e-14, 'e' );
	assertIPIVEq( IPIV, tc.ipiv_conv, 'ipiv_conv' );
}

/**
* Helper that runs the revert path on a fixture case and asserts the result.
*
* @private
* @param {string} uplo - uplo string
* @param {Object} tcConv - convert fixture case
* @param {Object} tcRev - revert fixture case
* @param {NonNegativeInteger} N - matrix order
* @param {Function} [fn=zsyconvf] - routine to call (`base` for cases that rely on the reference's out-of-bounds 2-by-2 revert access)
*/
function runRevert( uplo, tcConv, tcRev, N, fn ) {

	const A = new Complex128Array( tcConv.a_converted );
	const IPIV = convertIPIV( tcConv.ipiv_conv );
	const E = new Complex128Array( tcConv.e );
	const info = ( fn || zsyconvf )( uplo, 'revert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tcRev.a_reverted, 1e-14, 'a_reverted' );
	assertIPIVEq( IPIV, tcRev.ipiv_rev, 'ipiv_rev' );
}

test( 'zsyconvf: upper_convert (1x1 pivots)', function t() {
	runConvert( 'upper', findCase( 'upper_convert' ), 4 );
});

test( 'zsyconvf: upper_revert (1x1 pivots)', function t() {
	runRevert( 'upper', findCase( 'upper_convert' ), findCase( 'upper_revert' ), 4 );
});

test( 'zsyconvf: lower_convert (1x1 pivots)', function t() {
	runConvert( 'lower', findCase( 'lower_convert' ), 4 );
});

test( 'zsyconvf: lower_revert (1x1 pivots)', function t() {
	runRevert( 'lower', findCase( 'lower_convert' ), findCase( 'lower_revert' ), 4 );
});

test( 'zsyconvf: n1_upper', function t() {

	const tc = findCase( 'n1_upper' );
	const A = new Complex128Array( tc.a_factored );
	const IPIV = convertIPIV( tc.ipiv );
	const E = new Complex128Array( 1 );
	const info = zsyconvf( 'upper', 'convert', 1, A, 1, 1, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a_converted, 1e-14, 'a_converted' );
	assertArrayClose( toArray( reinterpret( E, 0 ) ), tc.e, 1e-14, 'e' );
});

test( 'zsyconvf: n1_lower', function t() {

	const tc = findCase( 'n1_lower' );
	const A = new Complex128Array( tc.a_factored );
	const IPIV = convertIPIV( tc.ipiv );
	const E = new Complex128Array( 1 );
	const info = zsyconvf( 'lower', 'convert', 1, A, 1, 1, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a_converted, 1e-14, 'a_converted' );
	assertArrayClose( toArray( reinterpret( E, 0 ) ), tc.e, 1e-14, 'e' );
});

test( 'zsyconvf: upper_2x2_convert', function t() {
	runConvert( 'upper', findCase( 'upper_2x2_convert' ), 4 );
});

test( 'zsyconvf: upper_2x2_revert', function t() {
	// Reference UB (LAPACK 3.12.0 zsyconvf.f, 2-by-2 revert): IP = -IPIV(I) is a negative row index here, so the result depends on the storage layout; call `base.js` directly, since the wrapper replay (ticket 0074) cannot map it onto the layout wrapper.
	runRevert( 'upper', findCase( 'upper_2x2_convert' ), findCase( 'upper_2x2_revert' ), 4, base );
});

test( 'zsyconvf: lower_2x2_convert', function t() {
	runConvert( 'lower', findCase( 'lower_2x2_convert' ), 4 );
});

test( 'zsyconvf: lower_2x2_revert', function t() {
	runRevert( 'lower', findCase( 'lower_2x2_convert' ), findCase( 'lower_2x2_revert' ), 4 );
});

test( 'zsyconvf: upper_swap_convert (2x2 with non-trivial swap)', function t() {
	runConvert( 'upper', findCase( 'upper_swap_convert' ), 4 );
});

test( 'zsyconvf: upper_swap_revert', function t() {
	runRevert( 'upper', findCase( 'upper_swap_convert' ), findCase( 'upper_swap_revert' ), 4 );
});

test( 'zsyconvf: upper_1x1_swap_convert', function t() {
	// ZSYTRF chose no interchange for this input (`ipiv_trf` is the identity), so the conversion leaves A unchanged and E zero.
	const tc = findCase( 'upper_1x1_swap_convert' );
	const A = new Complex128Array( tc.a_factored );
	const IPIV = convertIPIV( tc.ipiv_trf );
	const E = new Complex128Array( 4 );
	const info = zsyconvf( 'upper', 'convert', 4, A, 1, 4, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, tc.info_conv, 'info_conv' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a_converted, 1e-14, 'a_converted' );
	assertArrayClose( toArray( reinterpret( E, 0 ) ), tc.e, 1e-14, 'e' );
	assertIPIVEq( IPIV, tc.ipiv_conv, 'ipiv_conv' );
});

test( 'zsyconvf: upper_1x1_swap_revert', function t() {
	const tcConv = findCase( 'upper_1x1_swap_convert' );
	const tc = findCase( 'upper_1x1_swap_revert' );
	const A = new Complex128Array( tcConv.a_converted );
	const IPIV = convertIPIV( tcConv.ipiv_conv );
	const E = new Complex128Array( tcConv.e );
	const info = zsyconvf( 'upper', 'revert', 4, A, 1, 4, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, tc.info_rev, 'info_rev' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a_reverted, 1e-14, 'a_reverted' );
	assertIPIVEq( IPIV, tc.ipiv_rev, 'ipiv_rev' );
});

test( 'zsyconvf: lower_swap_convert (1x1 with non-trivial swap)', function t() {
	runConvert( 'lower', findCase( 'lower_swap_convert' ), 4 );
});

test( 'zsyconvf: lower_swap_revert', function t() {
	runRevert( 'lower', findCase( 'lower_swap_convert' ), findCase( 'lower_swap_revert' ), 4 );
});

test( 'zsyconvf: quick return N=0', function t() {

	const A = new Complex128Array( 0 );
	const E = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const info = zsyconvf( 'upper', 'convert', 0, A, 1, 1, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zsyconvf: upper round-trip with artificial 1x1 swap', function t() {
	// Exercises upper convert/revert 1x1 swap loops via a non-trivial IPIV.
	let info, i;

	const IPIV = new Int32Array( [ 0, 0, 1, 3 ] );
	const N = 4;
	const A0 = new Complex128Array( 16 );
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Av0 = reinterpret( A0, 0 );
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < N*N; i++ ) {
		Av0[ (2*i) ] = i + 1;
		Av0[ (2*i) + 1 ] = -( i + 1 );
	}
	for ( i = 0; i < 2*N*N; i++ ) {
		Av[ i ] = Av0[ i ];
	}
	info = zsyconvf( 'upper', 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'convert info' );
	info = zsyconvf( 'upper', 'revert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'revert info' );
	assertArrayClose( toArray( Av ), toArray( Av0 ), 1e-14, 'A round-trip' );
});

test( 'zsyconvf: lower round-trip with artificial 1x1 swap', function t() {
	// Exercises lower convert/revert 1x1 swap loops.
	let info, i;

	const IPIV = new Int32Array( [ 0, 3, 2, 3 ] );
	const N = 4;
	const A0 = new Complex128Array( 16 );
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Av0 = reinterpret( A0, 0 );
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < N*N; i++ ) {
		Av0[ (2*i) ] = i + 1;
		Av0[ (2*i) + 1 ] = -( i + 1 );
	}
	for ( i = 0; i < 2*N*N; i++ ) {
		Av[ i ] = Av0[ i ];
	}
	info = zsyconvf( 'lower', 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'convert info' );
	info = zsyconvf( 'lower', 'revert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'revert info' );
	assertArrayClose( toArray( Av ), toArray( Av0 ), 1e-14, 'A round-trip' );
});

test( 'zsyconvf: upper 2x2 pivot at non-trailing position with swap', function t() {
	// IPIV = [0, 0, -1, 3]: at i=2 (2x2), ip=~-1=0, i<N-1, ip !== i-1 → swap loop entered.
	let i;

	const IPIV = new Int32Array( [ 0, 0, -1, 3 ] );
	const N = 4;
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < N*N; i++ ) {
		Av[ (2*i) ] = i + 1;
		Av[ (2*i) + 1 ] = -( i + 1 );
	}
	const info = zsyconvf( 'upper', 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'convert info' );
});

test( 'zsyconvf: lower 2x2 pivot at non-leading position with swap', function t() {
	// IPIV = [0, 1, -1, 3]: at i=2 (2x2), ip=0, i>0, ip !== i+1 → swap loop entered.
	let i;

	const IPIV = new Int32Array( [ 0, 1, -1, 3 ] );
	const N = 4;
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < N*N; i++ ) {
		Av[ (2*i) ] = i + 1;
		Av[ (2*i) + 1 ] = -( i + 1 );
	}
	const info = zsyconvf( 'lower', 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'convert info' );
});

test( 'zsyconvf: lower revert 2x2 pivot at non-leading position', function t() {
	// IPIV = [0, 1, 2, -1]: lower revert at i=3 2x2, decrements i to 2 (i>0 true).
	let i;

	const IPIV = new Int32Array( [ 0, 1, 2, -1 ] );
	const N = 4;
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Av = reinterpret( A, 0 );
	for ( i = 0; i < N*N; i++ ) {
		Av[ (2*i) ] = i + 1;
		Av[ (2*i) + 1 ] = -( i + 1 );
	}

	// Reference UB (LAPACK 3.12.0 zsyconvf.f, 2-by-2 revert): convert stores IPIV(I) = I, and revert then forms IP = -IPIV(I), a negative ("phantom") row index, so ZSWAP addresses storage outside the matrix. The result depends on the storage layout, so this case calls `base.js` directly: the wrapper replay (ticket 0074) cannot map a layout-dependent out-of-bounds access onto the layout wrapper.
	const info = base( 'lower', 'revert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zsyconvf: upper revert VALUE path with 2x2', function t() {
	// After permutations IPIV becomes [0,-2,-2,3]; value loop reinserts E[2] into A[1,2].

	const IPIV = new Int32Array( [ 0, -2, 2, 3 ] );
	const N = 4;
	const A = new Complex128Array( 16 );
	const E = new Complex128Array( 4 );
	const Ev = reinterpret( E, 0 );
	Ev[ 4 ] = 7.5;
	Ev[ 5 ] = -1.25;

	// Reference UB (LAPACK 3.12.0 zsyconvf.f, 2-by-2 revert): convert stores IPIV(I) = I, and revert then forms IP = -IPIV(I), a negative ("phantom") row index, so ZSWAP addresses storage outside the matrix. The result depends on the storage layout, so this case calls `base.js` directly: the wrapper replay (ticket 0074) cannot map a layout-dependent out-of-bounds access onto the layout wrapper.
	const info = base( 'upper', 'revert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0, 'info' );
	const Av = reinterpret( A, 0 );
	const ia = ( 1 + ( 2 * N ) ) * 2;
	assert.equal( Av[ ia ], 7.5, 'A[1,2].re' );
	assert.equal( Av[ ia + 1 ], -1.25, 'A[1,2].im' );
});
