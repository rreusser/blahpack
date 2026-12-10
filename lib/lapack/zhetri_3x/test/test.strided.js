/* eslint-disable no-restricted-syntax */

// MODULES //

import path from 'node:path';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zhetri3x from './../lib/strided.js';
import { EXACT } from './../../../../test/harness/exact.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const lines = readFileSync( path.join( fixtureDir, 'zhetri_3x.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});

// The Fortran test uses NMAX=6 as the declared leading dimension.
const LDA = 6;


// FUNCTIONS //

/**
* Finds a fixture by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture entry
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Converts a Fortran 1-based IPIV array into the JS convention used by `zhetrf_rk`.
*
* @private
* @param {Array<number>} ipivF - Fortran 1-based pivot array
* @returns {Int32Array} JS-convention pivot array
*/
function convertIpiv( ipivF ) {
	let i;
	const out = new Int32Array( ipivF.length );
	for ( i = 0; i < ipivF.length; i++ ) {
		out[ i ] = ( ipivF[ i ] > 0 ) ? ( ipivF[ i ] - 1 ) : ipivF[ i ];
	}
	return out;
}

/**
* Asserts approximate scalar equality.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Formats a number, showing the sign of a zero.
*
* @private
* @param {number} v - value
* @returns {string} formatted value
*/
function fmt( v ) {
	return ( Object.is( v, -0.0 ) ) ? '-0' : String( v );
}

/**
* Asserts that a Hermitian triangle matches a reference column-major interleaved complex buffer with leading dimension `LDA`, value for value.
*
* ## Notes
*
* -   Every entry matches the reference bit for bit, the sign of a zero included, unless `byValue` is set: then zeros of either sign compare equal.
*
* @private
* @param {Float64Array} actualView - computed Float64 view
* @param {Array<number>} expected - reference interleaved re/im array
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {string} msg - assertion message
* @param {boolean} [byValue=false] - whether to compare by value
*/
function assertTriangleEqual( actualView, expected, uplo, N, msg, byValue ) {
	const same = ( byValue ) ? function eq( a, b ) {
		return a === b;
	} : Object.is;
	let idx, lo, hi, i, j;
	for ( j = 0; j < N; j++ ) {
		lo = ( uplo === 'upper' ) ? 0 : j;
		hi = ( uplo === 'upper' ) ? j : N - 1;
		for ( i = lo; i <= hi; i++ ) {
			idx = 2 * ( i + ( j * LDA ) );
			assert.ok( same( actualView[ idx ], expected[ idx ] ), msg + '[' + i + ',' + j + '].re: expected ' + fmt( expected[ idx ] ) + ', got ' + fmt( actualView[ idx ] ) ); // eslint-disable-line max-len
			assert.ok( same( actualView[ idx + 1 ], expected[ idx + 1 ] ), msg + '[' + i + ',' + j + '].im: expected ' + fmt( expected[ idx + 1 ] ) + ', got ' + fmt( actualView[ idx + 1 ] ) ); // eslint-disable-line max-len
		}
	}
}

/**
* Rehydrates a Complex128Array from interleaved re/im float data.
*
* @private
* @param {Array<number>} data - interleaved real/imag data
* @returns {Complex128Array} complex array
*/
function makeComplex( data ) {
	let i;
	const buf = new Float64Array( data.length );
	for ( i = 0; i < data.length; i++ ) {
		buf[ i ] = data[ i ];
	}
	return new Complex128Array( buf.buffer );
}

/**
* Runs a fixture-driven test.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {PositiveInteger} nb - block size
* @param {Object} tc - fixture entry
* @param {boolean} [byValue=false] - whether zeros of either sign compare equal
*/
function runFixture( uplo, N, nb, tc, byValue ) {

	const A = makeComplex( tc.a_factored );
	const e = makeComplex( tc.e );
	const ipiv = convertIpiv( tc.ipiv );
	const ldwork = N + nb + 1;
	const work = new Complex128Array( ldwork * ( nb + 3 ) );
	const info = zhetri3x( uplo, N, A, 1, LDA, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0, nb );
	assert.equal( info, tc.info, 'info' );

	const Aview = new Float64Array( A.buffer );
	assertTriangleEqual( Aview, tc.a_inv, uplo, N, tc.name + ': a_inv', byValue );
}


// TESTS //

test( 'zhetri_3x: 4x4 upper definite, nb=2', function t() {
	runFixture( 'upper', 4, 2, findCase( '4x4_upper_def_nb2' ) );
});

test( 'zhetri_3x: 4x4 lower definite, nb=2', function t() {
	runFixture( 'lower', 4, 2, findCase( '4x4_lower_def_nb2' ) );
});

test( 'zhetri_3x: 4x4 upper indefinite (2x2 pivots), nb=2', function t() {
	runFixture( 'upper', 4, 2, findCase( '4x4_upper_indef_nb2' ) );
});

test( 'zhetri_3x: 4x4 lower indefinite (2x2 pivots), nb=2', function t() {
	runFixture( 'lower', 4, 2, findCase( '4x4_lower_indef_nb2' ) );
});

test( 'zhetri_3x: 5x5 lower mixed pivots, nb=2', function t() {
	runFixture( 'lower', 5, 2, findCase( '5x5_lower_mixed_nb2' ) );
});

test( 'zhetri_3x: 5x5 upper mixed pivots, nb=3', function t() {
	runFixture( 'upper', 5, 3, findCase( '5x5_upper_mixed_nb3' ) );
});

test( 'zhetri_3x: 4x4 lower, 2x2 pivot in rows 2:3 below the first block, nb=2', function t() {
	const tc = findCase( '4x4_lower_tail2x2_nb2' );
	const N = 4;
	const nb = 2;
	const A = makeComplex( tc.a_factored );
	const e = makeComplex( tc.e );
	const ipiv = convertIpiv( tc.ipiv );
	const work = new Complex128Array( ( N + nb + 1 ) * ( nb + 3 ) );
	let idx, i, j;

	const info = zhetri3x( 'lower', N, A, 1, LDA, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0, nb );
	assert.equal( info, tc.info, 'info' );

	// The 2x2 block of inv(D) (rows 2:3) multiplies L21 of the block at cut=0, so every entry of that block reaches A; the triangle matches the reference bit for bit:
	const Aview = new Float64Array( A.buffer );
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			idx = 2 * ( i + ( j * LDA ) );
			assert.ok( Object.is( Aview[ idx ], tc.a_inv[ idx ] ), 'a_inv[' + i + ',' + j + '].re: expected ' + tc.a_inv[ idx ] + ', got ' + Aview[ idx ] );
			assert.ok( Object.is( Aview[ idx + 1 ], tc.a_inv[ idx + 1 ] ), 'a_inv[' + i + ',' + j + '].im: expected ' + tc.a_inv[ idx + 1 ] + ', got ' + Aview[ idx + 1 ] );
		}
	}
});

test( 'zhetri_3x: real indefinite battery (2x2 pivots with D < 0), N=6, nb=1, 2, 3 and 6 (one block), both triangles', function t() {
	// Bit for bit, zero signs included. Two cases differ from the reference in the sign of a zero only through the componentwise mixed real/complex tier (CONVENTIONS C6, ticket 0152), so the default tier compares them by value:
	const TIER = [ 'real_L_nb3_30', 'real_L_nb2_36' ];
	let count = 0;
	let tc;
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		tc = fixture[ i ];
		if ( tc.name.indexOf( 'real_' ) !== 0 ) {
			continue;
		}
		runFixture( ( tc.upper === 1 ) ? 'upper' : 'lower', tc.n, tc.nb, tc, !EXACT && TIER.indexOf( tc.name ) >= 0 );
		count += 1;
	}
	assert.equal( count, 49, 'battery size' );
});

test( 'zhetri_3x: N=1 lower trivial inverse', function t() {
	const tc = findCase( 'n_one_lower' );
	const A = new Complex128Array( LDA );
	A.set( [ 5.0, 0.0 ], 0 );
	const e = new Complex128Array( 1 );
	const ipiv = new Int32Array( [ 0 ] );
	const ldwork = 1 + 1 + 1;
	const work = new Complex128Array( ldwork * 4 );
	const info = zhetri3x( 'lower', 1, A, 1, LDA, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0, 1 );
	assert.equal( info, tc.info, 'info' );
	const Aview = new Float64Array( A.buffer );
	assertClose( Aview[ 0 ], tc.a_inv[ 0 ], 1e-14, 'A[0,0].re' );
	assertClose( Aview[ 1 ], tc.a_inv[ 1 ], 1e-14, 'A[0,0].im' );
});

test( 'zhetri_3x: N=0 quick return', function t() {
	const A = new Complex128Array( 0 );
	const e = new Complex128Array( 0 );
	const ipiv = new Int32Array( 0 );
	const work = new Complex128Array( 1 );
	const info = zhetri3x( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0, 1 );
	assert.equal( info, 0, 'info' );
});

test( 'zhetri_3x: validation throws on invalid uplo', function t() {
	let ipiv, work, A, e;
	A = new Complex128Array( 4 );
	e = new Complex128Array( 2 );
	ipiv = new Int32Array( 2 );
	work = new Complex128Array( 10 );
	assert.throws( function fn() {
		zhetri3x( 'invalid', 2, A, 1, 2, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0, 1 );
	}, TypeError );
});
