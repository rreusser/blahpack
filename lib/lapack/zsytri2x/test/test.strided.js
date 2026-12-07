/* eslint-disable no-restricted-syntax */

// MODULES //

import path from 'node:path';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zsytri2x from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const lines = readFileSync( path.join( fixtureDir, 'zsytri2x.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
* Converts a Fortran 1-based IPIV array into the JS convention used by `zsyconv`/`zsytri2x`: non-negative `0`-based indices for `1x1` blocks and bitwise-NOT-encoded indices for `2x2` blocks.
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
* Asserts triangle equality against a reference column-major interleaved complex buffer with `LDA`-row storage.
*
* @private
* @param {Float64Array} actualView - computed Float64 view
* @param {Array<number>} expected - reference interleaved re/im array
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertTriangleClose( actualView, expected, uplo, N, tol, msg ) {
	let scale, idx, lo, hi, i, j;

	// Normwise over the triangle: rounding-level entries are not bit-exact under the JS summation order (tickets 0133, 0145):
	scale = 0.0;
	for ( j = 0; j < N; j++ ) {
		lo = ( uplo === 'upper' ) ? 0 : j;
		hi = ( uplo === 'upper' ) ? j : N - 1;
		for ( i = lo; i <= hi; i++ ) {
			idx = 2 * ( i + ( j * LDA ) );
			scale = Math.max( scale, Math.abs( expected[ idx ] ), Math.abs( expected[ idx + 1 ] ) ); // eslint-disable-line max-len
		}
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( j = 0; j < N; j++ ) {
		lo = ( uplo === 'upper' ) ? 0 : j;
		hi = ( uplo === 'upper' ) ? j : N - 1;
		for ( i = lo; i <= hi; i++ ) {
			idx = 2 * ( i + ( j * LDA ) );
			assert.ok( Math.abs( actualView[ idx ] - expected[ idx ] ) / scale <= tol, msg + '[' + i + ',' + j + '].re: expected ' + expected[ idx ] + ', got ' + actualView[ idx ] ); // eslint-disable-line max-len
			assert.ok( Math.abs( actualView[ idx + 1 ] - expected[ idx + 1 ] ) / scale <= tol, msg + '[' + i + ',' + j + '].im: expected ' + expected[ idx + 1 ] + ', got ' + actualView[ idx + 1 ] ); // eslint-disable-line max-len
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
*/
function runFixture( uplo, N, nb, tc ) {

	const A = makeComplex( tc.a_factored );
	const ipiv = convertIpiv( tc.ipiv );
	const ldwork = N + nb + 1;
	const work = new Complex128Array( ldwork * ( nb + 3 ) );
	const info = zsytri2x( uplo, N, A, 1, LDA, 0, ipiv, 1, 0, work, 1, 0, nb );
	assert.equal( info, tc.info, 'info' );

	const Aview = new Float64Array( A.buffer );
	assertTriangleClose( Aview, tc.a_inv, uplo, N, 1e-10, 'a_inv' );
}


// TESTS //

test( 'zsytri2x: 4x4 upper definite, nb=2', function t() {
	runFixture( 'upper', 4, 2, findCase( '4x4_upper_def_nb2' ) );
});

test( 'zsytri2x: 4x4 lower definite, nb=2', function t() {
	runFixture( 'lower', 4, 2, findCase( '4x4_lower_def_nb2' ) );
});

test( 'zsytri2x: 4x4 upper indefinite (2x2 pivots), nb=2', function t() {
	runFixture( 'upper', 4, 2, findCase( '4x4_upper_indef_nb2' ) );
});

test( 'zsytri2x: 4x4 lower indefinite (2x2 pivots), nb=2', function t() {
	runFixture( 'lower', 4, 2, findCase( '4x4_lower_indef_nb2' ) );
});

test( 'zsytri2x: 5x5 lower mixed pivots, nb=2', function t() {
	runFixture( 'lower', 5, 2, findCase( '5x5_lower_mixed_nb2' ) );
});

test( 'zsytri2x: 5x5 upper mixed pivots, nb=3', function t() {
	runFixture( 'upper', 5, 3, findCase( '5x5_upper_mixed_nb3' ) );
});

test( 'zsytri2x: 6x6 lower mixed pivots, nb=4 (larger block)', function t() {
	runFixture( 'lower', 6, 4, findCase( '6x6_lower_mixed_nb4' ) );
});

test( 'zsytri2x: N=1 lower trivial inverse', function t() {
	const tc = findCase( 'n_one_lower' );
	const A = new Complex128Array( LDA );
	A.set( [ 5.0, 2.0 ], 0 );
	const ipiv = new Int32Array( [ 0 ] );
	const ldwork = 1 + 1 + 1;
	const work = new Complex128Array( ldwork * 4 );
	const info = zsytri2x( 'lower', 1, A, 1, LDA, 0, ipiv, 1, 0, work, 1, 0, 1 );
	assert.equal( info, tc.info, 'info' );
	const Aview = new Float64Array( A.buffer );
	assertClose( Aview[ 0 ], tc.a_inv[ 0 ], 1e-14, 'A[0,0].re' );
	assertClose( Aview[ 1 ], tc.a_inv[ 1 ], 1e-14, 'A[0,0].im' );
});

test( 'zsytri2x: N=0 quick return', function t() {
	const A = new Complex128Array( 0 );
	const ipiv = new Int32Array( 0 );
	const work = new Complex128Array( 1 );
	const info = zsytri2x( 'lower', 0, A, 1, 1, 0, ipiv, 1, 0, work, 1, 0, 1 );
	assert.equal( info, 0, 'info' );
});

test( 'zsytri2x: validation throws on invalid uplo', function t() {
	let ipiv, work, A;
	A = new Complex128Array( 4 );
	ipiv = new Int32Array( 2 );
	work = new Complex128Array( 10 );
	assert.throws( function fn() {
		zsytri2x( 'invalid', 2, A, 1, 2, 0, ipiv, 1, 0, work, 1, 0, 1 );
	}, TypeError );
});

test( 'zsytri2x: 2x2 pivot blocks match the reference bit for bit, signed zeros included (AKKP1 = T / T is computed, and -AKKP1 / D is the negated quotient)', function t() {
	let Aview, work, info, uplo, name, idx, tc, A, i, j, k;
	const names = [ 'real_2x2_pivot_upper', 'real_2x2_pivot_lower', 'complex_2x2_pivot_upper', 'complex_2x2_pivot_lower' ];
	for ( k = 0; k < names.length; k++ ) {
		name = names[ k ];
		tc = findCase( name );
		uplo = ( name.indexOf( 'upper' ) >= 0 ) ? 'upper' : 'lower';
		A = makeComplex( tc.a_factored );
		work = new Complex128Array( ( 2 + 2 + 1 ) * ( 2 + 3 ) );
		info = zsytri2x( uplo, 2, A, 1, LDA, 0, convertIpiv( tc.ipiv ), 1, 0, work, 1, 0, 2 );
		assert.equal( info, tc.info, name + ':info' );
		Aview = new Float64Array( A.buffer );
		for ( j = 0; j < 2; j++ ) {
			for ( i = 0; i < 2; i++ ) {
				if ( ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
					idx = 2 * ( i + ( j * LDA ) );
					assert.ok( Object.is( Aview[ idx ], tc.a_inv[ idx ] ), name + '[' + i + ',' + j + '].re: expected ' + tc.a_inv[ idx ] + ', got ' + Aview[ idx ] );
					assert.ok( Object.is( Aview[ idx + 1 ], tc.a_inv[ idx + 1 ] ), name + '[' + i + ',' + j + '].im: expected ' + tc.a_inv[ idx + 1 ] + ', got ' + Aview[ idx + 1 ] );
				}
			}
		}
	}
});
