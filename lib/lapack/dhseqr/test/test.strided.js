/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dhseqr from './../lib/strided.js';
import dlahqr from './../../dlahqr/lib/base.js';
import dlaqr0 from './../../dlaqr0/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';

// FIXTURES //

import eigenvalues_only_6x6 from './fixtures/eigenvalues_only_6x6.json' with { type: 'json' };
import schur_with_z_init_4x4 from './fixtures/schur_with_z_init_4x4.json' with { type: 'json' };
import schur_with_z_update_4x4 from './fixtures/schur_with_z_update_4x4.json' with { type: 'json' };
import schur_no_z_4x4 from './fixtures/schur_no_z_4x4.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import n2_complex from './fixtures/n2_complex.json' with { type: 'json' };
import ilo_eq_ihi from './fixtures/ilo_eq_ihi.json' with { type: 'json' };
import complex_pairs_6x6 from './fixtures/complex_pairs_6x6.json' with { type: 'json' };
import partial_range_6x6 from './fixtures/partial_range_6x6.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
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
* Builds an N-by-N column-major matrix from Fortran-style assignments.
* Returns a Float64Array of length N*N with stride1=1, stride2=N.
*
* @param {NonNegativeInteger} N - matrix dimension
* @param {Array} entries - array of [row, col, value] (0-based)
* @returns {Float64Array} column-major matrix
*/
function makeMatrix( N, entries ) {
	const A = new Float64Array( N * N );
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		A[ entries[ k ][ 0 ] + ( entries[ k ][ 1 ] * N ) ] = entries[ k ][ 2 ];
	}
	return A;
}

/**
* Extracts a 1D array from a column-major matrix.
*
* @param {Float64Array} A - column-major matrix
* @param {integer} N - matrix dimension
* @returns {Array} extracted column-major values as plain array
*/
function matrixToArray( A, N ) {
	const result = [];
	let i;
	for ( i = 0; i < N * N; i++ ) {
		result.push( A[ i ] );
	}
	return result;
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

test( 'dhseqr: eigenvalues_only_6x6', function t() {

	const tc = eigenvalues_only_6x6;
	const N = 6;
	const H = makeMatrix( N, [
		[ 0, 0, 4.0 ],
		[ 0, 1, 3.0 ],
		[ 0, 2, 2.0 ],
		[ 0, 3, 1.0 ],
		[ 0, 4, 0.5 ],
		[ 0, 5, 0.1 ], // eslint-disable-line max-len
		[ 1, 0, 1.0 ],
		[ 1, 1, 4.0 ],
		[ 1, 2, 3.0 ],
		[ 1, 3, 2.0 ],
		[ 1, 4, 1.0 ],
		[ 1, 5, 0.5 ], // eslint-disable-line max-len
		[ 2, 1, 1.0 ],
		[ 2, 2, 4.0 ],
		[ 2, 3, 3.0 ],
		[ 2, 4, 2.0 ],
		[ 2, 5, 1.0 ],
		[ 3, 2, 1.0 ],
		[ 3, 3, 4.0 ],
		[ 3, 4, 3.0 ],
		[ 3, 5, 2.0 ],
		[ 4, 3, 1.0 ],
		[ 4, 4, 4.0 ],
		[ 4, 5, 3.0 ],
		[ 5, 4, 1.0 ],
		[ 5, 5, 4.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'eigenvalues', 'none', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	const actualWR = toArray( WR ).sort( function ( a, b ) { return a - b; } );
	const expectedWR = tc.wr.slice().sort( function ( a, b ) { return a - b; } );
	assertArrayClose( actualWR, expectedWR, 1e-12, 'wr' );
	const actualWI = toArray( WI ).sort( function ( a, b ) { return a - b; } );
	const expectedWI = tc.wi.slice().sort( function ( a, b ) { return a - b; } );
	assertArrayClose( actualWI, expectedWI, 1e-12, 'wi' );
});

test( 'dhseqr: schur_with_z_init_4x4', function t() {

	const tc = schur_with_z_init_4x4;
	const N = 4;
	const H = makeMatrix( N, [
		[ 0, 0, 4.0 ],
		[ 0, 1, 3.0 ],
		[ 0, 2, 2.0 ],
		[ 0, 3, 1.0 ],
		[ 1, 0, 1.0 ],
		[ 1, 1, 4.0 ],
		[ 1, 2, 3.0 ],
		[ 1, 3, 2.0 ],
		[ 2, 1, 1.0 ],
		[ 2, 2, 4.0 ],
		[ 2, 3, 3.0 ],
		[ 3, 2, 1.0 ],
		[ 3, 3, 4.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
	assertArrayClose( matrixToArray( Z, N ), tc.z, 1e-12, 'z' );
});

test( 'dhseqr: schur_with_z_update_4x4', function t() {

	const tc = schur_with_z_update_4x4;
	const N = 4;
	const H = makeMatrix( N, [
		[ 0, 0, 2.0 ],
		[ 0, 1, 1.0 ],
		[ 0, 2, 0.5 ],
		[ 0, 3, 0.1 ],
		[ 1, 0, 3.0 ],
		[ 1, 1, 1.0 ],
		[ 1, 2, 2.0 ],
		[ 1, 3, 0.5 ],
		[ 2, 1, 1.0 ],
		[ 2, 2, 3.0 ],
		[ 2, 3, 1.0 ],
		[ 3, 2, 0.5 ],
		[ 3, 3, 4.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = makeMatrix( N, [
		[ 0, 0, 1.0 ], [ 1, 1, 1.0 ], [ 2, 2, 1.0 ], [ 3, 3, 1.0 ]
	]);
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'update', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
	assertArrayClose( matrixToArray( Z, N ), tc.z, 1e-12, 'z' );
});

test( 'dhseqr: schur_no_z_4x4', function t() {

	const tc = schur_no_z_4x4;
	const N = 4;
	const H = makeMatrix( N, [
		[ 0, 0, 4.0 ],
		[ 0, 1, 3.0 ],
		[ 0, 2, 2.0 ],
		[ 0, 3, 1.0 ],
		[ 1, 0, 1.0 ],
		[ 1, 1, 4.0 ],
		[ 1, 2, 3.0 ],
		[ 1, 3, 2.0 ],
		[ 2, 1, 1.0 ],
		[ 2, 2, 4.0 ],
		[ 2, 3, 3.0 ],
		[ 3, 2, 1.0 ],
		[ 3, 3, 4.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'none', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
});

test( 'dhseqr: n0', function t() {

	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const H = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dhseqr( 'schur', 'initialize', 0, 0, -1, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, Z, 1, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dhseqr: n1', function t() {

	const tc = n1;
	const N = 1;
	const H = new Float64Array( [ 7.0 ] );
	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, Z, 1, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertClose( WR[ 0 ], tc.wr1, 1e-14, 'wr1' );
	assertClose( WI[ 0 ], tc.wi1, 1e-14, 'wi1' );
	assertClose( H[ 0 ], tc.h11, 1e-14, 'h11' );
	assertClose( Z[ 0 ], tc.z11, 1e-14, 'z11' );
});

test( 'dhseqr: n2_complex', function t() {

	const tc = n2_complex;
	const N = 2;
	const H = makeMatrix( N, [
		[ 0, 0, 0.0 ],
		[ 0, 1, -2.0 ],
		[ 1, 0, 1.0 ],
		[ 1, 1, 0.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
	assertArrayClose( matrixToArray( Z, N ), tc.z, 1e-12, 'z' );
});

test( 'dhseqr: ilo_eq_ihi', function t() {

	const tc = ilo_eq_ihi;
	const N = 4;
	const H = makeMatrix( N, [
		[ 0, 0, 5.0 ],
		[ 0, 1, 3.0 ],
		[ 0, 2, 2.0 ],
		[ 0, 3, 1.0 ],
		[ 1, 1, 4.0 ],
		[ 1, 2, 3.0 ],
		[ 1, 3, 2.0 ],
		[ 2, 2, 3.0 ],
		[ 2, 3, 1.0 ],
		[ 3, 3, 7.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'none', N, 1, 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertClose( WR[ 1 ], tc.wr2, 1e-14, 'wr2' );
	assertClose( WI[ 1 ], tc.wi2, 1e-14, 'wi2' );
});

test( 'dhseqr: complex_pairs_6x6', function t() {

	const tc = complex_pairs_6x6;
	const N = 6;
	const H = makeMatrix( N, [
		[ 0, 0, 1.0 ],
		[ 0, 1, -2.0 ],
		[ 0, 2, 1.0 ],
		[ 0, 3, 0.5 ],
		[ 0, 4, 0.1 ],
		[ 0, 5, 0.2 ], // eslint-disable-line max-len
		[ 1, 0, 2.0 ],
		[ 1, 1, 1.0 ],
		[ 1, 2, -1.0 ],
		[ 1, 3, 0.3 ],
		[ 1, 4, 0.4 ],
		[ 1, 5, 0.1 ], // eslint-disable-line max-len
		[ 2, 1, 1.5 ],
		[ 2, 2, 2.0 ],
		[ 2, 3, -1.0 ],
		[ 2, 4, 0.5 ],
		[ 2, 5, 0.3 ],
		[ 3, 2, 1.0 ],
		[ 3, 3, 3.0 ],
		[ 3, 4, -2.0 ],
		[ 3, 5, 0.4 ],
		[ 4, 3, 2.0 ],
		[ 4, 4, 1.0 ],
		[ 4, 5, -1.0 ],
		[ 5, 4, 1.0 ],
		[ 5, 5, 2.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
	assertArrayClose( matrixToArray( Z, N ), tc.z, 1e-12, 'z' );
});

test( 'dhseqr: partial_range_6x6', function t() {

	const tc = partial_range_6x6;
	const N = 6;
	const H = makeMatrix( N, [
		[ 0, 0, 10.0 ],
		[ 0, 1, 1.0 ],
		[ 0, 2, 2.0 ],
		[ 0, 3, 3.0 ],
		[ 0, 4, 4.0 ],
		[ 0, 5, 5.0 ],
		[ 1, 1, 4.0 ],
		[ 1, 2, 3.0 ],
		[ 1, 3, 1.0 ],
		[ 1, 4, 0.5 ],
		[ 1, 5, 0.1 ],
		[ 2, 1, 1.0 ],
		[ 2, 2, 3.0 ],
		[ 2, 3, 2.0 ],
		[ 2, 4, 1.0 ],
		[ 2, 5, 0.2 ],
		[ 3, 2, 0.5 ],
		[ 3, 3, 2.0 ],
		[ 3, 4, 1.5 ],
		[ 3, 5, 0.3 ],
		[ 4, 3, 0.25 ],
		[ 4, 4, 1.0 ],
		[ 4, 5, 0.4 ],
		[ 5, 5, 20.0 ]
	]);
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );
	const info = dhseqr( 'schur', 'initialize', N, 1, 4, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( WR ), tc.wr, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ), tc.wi, 1e-12, 'wi' );
	assertArrayClose( matrixToArray( H, N ), tc.h, 1e-12, 'h' );
	assertArrayClose( matrixToArray( Z, N ), tc.z, 1e-12, 'z' );
});

/**
* Builds an N-by-N column-major Hessenberg matrix whose leading 3-by-3 block contains a NaN (so `dlahqr` cannot converge on it) and whose trailing block is decoupled (`H(4,3) = 0`).
*
* For N = 5 the trailing 2-by-2 block is `[[4,1],[-2,4]]` (eigenvalues `4 +/- i*sqrt(2)`); otherwise it is the symmetric tridiagonal Toeplitz matrix `tri(1,4,1)` of order N-3 (eigenvalues `4 + 2*cos(k*pi/(N-2))`).
*
* @private
* @param {integer} N - order
* @returns {Float64Array} matrix
*/
function nanLeadingBlock( N ) {
	const H = new Float64Array( N * N );
	let i;
	let j;

	H[ 0 ] = 1.0;
	H[ 1 ] = NaN;
	H[ N ] = 2.0;
	H[ N + 1 ] = 3.0;
	H[ N + 2 ] = 1.0;
	H[ ( 2 * N ) ] = 1.0;
	H[ ( 2 * N ) + 1 ] = 1.0;
	H[ ( 2 * N ) + 2 ] = 2.0;
	for ( j = 3; j < N; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			H[ i + ( j * N ) ] = 1.0;
		}
	}
	if ( N === 5 ) {
		H[ 3 + ( 3 * N ) ] = 4.0;
		H[ 3 + ( 4 * N ) ] = 1.0;
		H[ 4 + ( 3 * N ) ] = -2.0;
		H[ 4 + ( 4 * N ) ] = 4.0;
		return H;
	}
	for ( i = 3; i < N; i++ ) {
		H[ i + ( i * N ) ] = 4.0;
		if ( i < N - 1 ) {
			H[ i + ( ( i + 1 ) * N ) ] = 1.0;
			H[ i + 1 + ( i * N ) ] = 1.0;
		}
	}
	return H;
}

test( 'dhseqr: dlahqr non-convergence falls back to dlaqr0 on an embedded NL-by-NL matrix (N < NL)', function t() {
	const N = 5;
	const H = nanLeadingBlock( N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N );

	const info = dhseqr( 'eigenvalues', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len

	// Reference LAPACK 3.12.0 returns INFO = 3: the NaN-contaminated leading 3-by-3 block cannot converge.
	assert.equal( info, 3, 'info' );

	// Eigenvalues INFO+1:IHI are those successfully computed (the decoupled trailing block):
	assertClose( WR[ 3 ], 4.0, 1e-14, 'wr[3]' );
	assertClose( WR[ 4 ], 4.0, 1e-14, 'wr[4]' );
	assertClose( WI[ 3 ], Math.SQRT2, 1e-14, 'wi[3]' );
	assertClose( WI[ 4 ], -Math.SQRT2, 1e-14, 'wi[4]' );
});

test( 'dhseqr: the NaN block gives the same output on every call, once the code is optimized too (ticket 0160)', function t() {
	const N = 5;
	let first = null;
	let i;

	// util.copysign read a NaN's sign bit, which V8 changes between its interpreter and optimized code, so WI(2:3) came back as NaN on some calls and 0 on others.
	for ( i = 0; i < 200; i++ ) {
		const H = nanLeadingBlock( N );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		const Z = new Float64Array( N * N );
		const WORK = new Float64Array( N );
		const info = dhseqr( 'eigenvalues', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len
		const out = [ info ].concat( Array.from( WR ), Array.from( WI ), Array.from( H ) ).map( String ).join( ',' );
		if ( first === null ) {
			first = out;
		}
		assert.equal( out, first, 'call ' + i );
	}
});

test( 'dhseqr: dlahqr non-convergence falls back to dlaqr0 with the caller workspace (NL <= N <= NMIN)', function t() {
	const N = 50;
	const H = nanLeadingBlock( N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const WORK = new Float64Array( N * N );
	const expected = [];
	let actual;
	let k;

	const info = dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len

	// Reference LAPACK 3.12.0 returns INFO = 3:
	assert.equal( info, 3, 'info' );

	// Converged eigenvalues are those of tri(1,4,1) of order N-3:
	for ( k = 1; k <= N - 3; k++ ) {
		expected.push( 4.0 + ( 2.0 * Math.cos( k * Math.PI / ( N - 2 ) ) ) );
	}
	expected.sort( ascending );
	actual = toArray( WR ).slice( 3 ).sort( ascending );
	assertArrayClose( actual, expected, 1e-12, 'wr' );
	assertArrayClose( toArray( WI ).slice( 3 ), new Array( N - 3 ).fill( 0.0 ), 0.0, 'wi' );

	// Entries below the first subdiagonal are cleaned up on exit:
	for ( k = 2; k < N; k++ ) {
		assert.equal( H[ k ], 0.0, 'H(' + ( k + 1 ) + ',1)' );
	}

	/**
	* Ascending comparator.
	*
	* @private
	* @param {number} a - first value
	* @param {number} b - second value
	* @returns {number} comparison result
	*/
	function ascending( a, b ) {
		return a - b;
	}
});

test( 'dhseqr: the reference minimum max(1,N) suffices where dlaqr0\'s AED window passes 32 (its callees adapt, ticket 0100)', function t() {
	function run( N, WORK ) {
		const H = new Float64Array( N * N );
		const Z = new Float64Array( N * N );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		let info;
		let i;
		for ( i = 1; i < N; i++ ) {
			H[ i + ( ( i - 1 ) * N ) ] = 1.0;
		}
		H[ ( N - 1 ) * N ] = 1.0;
		for ( i = 0; i < N; i++ ) {
			Z[ i + ( i * N ) ] = 1.0;
		}
		info = dhseqr( 'schur', 'update', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, WORK, 1, 0 );
		return {
			'N': N,
			'info': info,
			're': WR,
			'im': WI,
			'out': [].concat( Array.from( WR ), Array.from( WI ), Array.from( H ), Array.from( Z ) )
		};
	}
	function checkRoots( r, msg ) {
		// The cyclic shift's eigenvalues are the N-th roots of unity, each once:
		const seen = new Uint8Array( r.N );
		let k;
		let i;
		assert.equal( r.info, 0, msg + ': info' );
		for ( i = 0; i < r.N; i++ ) {
			k = ( ( Math.round( Math.atan2( r.im[ i ], r.re[ i ] ) * r.N / ( 2.0 * Math.PI ) ) % r.N ) + r.N ) % r.N;
			assert.ok( Math.abs( r.re[ i ] - Math.cos( 2.0 * Math.PI * k / r.N ) ) <= 1e-10 && Math.abs( r.im[ i ] - Math.sin( 2.0 * Math.PI * k / r.N ) ) <= 1e-10, msg + ': eigenvalue ' + i + ' = ' + r.re[ i ] + ' + ' + r.im[ i ] + 'i' );
			assert.equal( seen[ k ], 0, msg + ': root ' + k + ' found twice' );
			seen[ k ] = 1;
		}
	}

	// Cyclic shift of order 300: AED stalls and the window grows past 32 with more than 32 undeflated shifts, where the JS callees used to block whatever WORK they got (ticket 0096). With the reference's minimum max(1,N) they now shrink NB or go unblocked:
	checkRoots( run( 300, new Float64Array( 300 ) ), 'max(1,N)' ); // on the old code this threw (minimum 33*floor((N-1)/3) + 2080)

	// One below the reference's minimum throws:
	assert.throws( function throws() {
		run( 300, new Float64Array( 299 ) );
	}, /work array must have at least 300 elements/ );

	// A narrow active block:
	assert.equal( dhseqr( 'eigenvalues', 'none', 300, 0, 29, new Float64Array( 300 * 300 ), 1, 300, 0, new Float64Array( 300 ), 1, 0, new Float64Array( 300 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 300 ), 1, 0 ), 0 );
});


// Hessenberg matrices already reduced outside the active block (0-based ILO, IHI), checked by property and, bit for bit, against the call DHSEQR makes (ticket 0174) //

/**
* Returns a deterministic pseudo-random generator of values in [-1,1).
*
* @private
* @param {integer} seed - seed
* @returns {Function} generator
*/
function rng( seed ) {
	let s = seed >>> 0;
	return function next() {
		s = ( Math.imul( s, 1664525 ) + 1013904223 ) >>> 0;
		return ( ( s / 4294967296 ) * 2.0 ) - 1.0;
	};
}

/**
* Returns an N-by-N column-major upper Hessenberg matrix whose subdiagonal is nonzero only in rows ilo+1..ihi (0-based), so rows and columns outside ilo..ihi are already upper triangular, as DGEBAL leaves them.
*
* @private
* @param {integer} N - order
* @param {integer} ilo - first row of the active block (0-based)
* @param {integer} ihi - last row of the active block (0-based)
* @param {integer} seed - seed
* @returns {Float64Array} matrix
*/
function reducedHessenberg( N, ilo, ihi, seed ) {
	const rand = rng( seed );
	const H = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			H[ i + ( j * N ) ] = rand();
		}
	}
	for ( i = ilo + 1; i <= ihi; i++ ) {
		H[ i + ( ( i - 1 ) * N ) ] = 0.5 + ( 0.5 * Math.abs( rand() ) );
	}
	return H;
}

/**
* Makes rows k0..ihi (0-based) of `H` a converged quasi-triangular block whose top is the standardized 2x2 block [3 2; -0.5 3] (eigenvalues 3 +- i), split from the rows above by H(k0,k0-1) = 0.
*
* @private
* @param {Float64Array} H - matrix (modified)
* @param {integer} N - order
* @param {integer} k0 - first converged row (0-based)
* @param {integer} ihi - last row of the active block (0-based)
*/
function convergedTail( H, N, k0, ihi ) {
	let i;
	for ( i = k0; i <= ihi; i++ ) {
		H[ i + ( ( i - 1 ) * N ) ] = 0.0;
	}
	H[ k0 + ( k0 * N ) ] = 3.0;
	H[ ( k0 + 1 ) + ( ( k0 + 1 ) * N ) ] = 3.0;
	H[ k0 + ( ( k0 + 1 ) * N ) ] = 2.0;
	H[ ( k0 + 1 ) + ( k0 * N ) ] = -0.5;
}

/**
* Makes rows and columns ilo..kend (0-based) of `H` the cyclic permutation (ones on the subdiagonal and in the top-right corner), on which the QR sweeps stall and the deflation window grows.
*
* @private
* @param {Float64Array} H - matrix (modified)
* @param {integer} N - order
* @param {integer} ilo - first row (0-based)
* @param {integer} kend - last row (0-based)
*/
function cyclicBlock( H, N, ilo, kend ) {
	let i;
	let j;
	for ( j = ilo; j <= kend; j++ ) {
		for ( i = ilo; i <= j; i++ ) {
			H[ i + ( j * N ) ] = 0.0;
		}
		if ( j > ilo ) {
			H[ j + ( ( j - 1 ) * N ) ] = 1.0;
		}
	}
	H[ ilo + ( kend * N ) ] = 1.0;
}

/**
* Returns an N-by-N column-major array of pseudo-random values.
*
* @private
* @param {integer} N - order
* @param {integer} seed - seed
* @returns {Float64Array} matrix
*/
function randomMatrix( N, seed ) {
	const rand = rng( seed );
	const A = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N * N; i++ ) {
		A[ i ] = rand();
	}
	return A;
}

/**
* Returns a DLAHQR replacement that converges rows k0..ihi (0-based) with the real DLAHQR and reports that rows ilo..k0-1 did not converge (INFO = k0, 1-based KBOT), as DLAHQR does when it reaches its iteration limit.
*
* @private
* @param {Object} state - holds `k0`
* @returns {Function} replacement
*/
function failingDlahqr( state ) {
	return function failing( wantt, wantz, N, ilo, ihi, H, sH1, sH2, oH, WR, sWR, oWR, WI, sWI, oWI, iloz, ihiz, Z, sZ1, sZ2, oZ ) { // eslint-disable-line max-params
		dlahqr( wantt, wantz, N, state.k0, ihi, H, sH1, sH2, oH, WR, sWR, oWR, WI, sWI, oWI, iloz, ihiz, Z, sZ1, sZ2, oZ );
		return state.k0;
	};
}

/**
* Runs `fcn` (the dhseqr signature) on copies of `H0` and `Z0` (unit strides, WR and WI filled with NaN, LWORK = N*N).
*
* @private
* @param {Function} fcn - dhseqr
* @param {string} job - job
* @param {string} compz - compz
* @param {integer} N - order
* @param {integer} ilo - ilo (0-based)
* @param {integer} ihi - ihi (0-based)
* @param {Float64Array} H0 - input matrix
* @param {Float64Array} Z0 - input Z
* @returns {Object} outputs
*/
function runDhseqr( fcn, job, compz, N, ilo, ihi, H0, Z0 ) {
	const H = new Float64Array( H0 );
	const Z = new Float64Array( Z0 );
	const WR = new Float64Array( N ).fill( NaN );
	const WI = new Float64Array( N ).fill( NaN );
	const info = fcn( job, compz, N, ilo, ihi, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, new Float64Array( N * N ), 1, 0 );
	return {
		'info': info,
		'H': H,
		'Z': Z,
		'WR': WR,
		'WI': WI
	};
}

/**
* Computes what DHSEQR computes, from its callees: the eigenvalues outside ILO..IHI from the diagonal, Z = I for COMPZ = 'initialize', then for N > NMIN = 75 one DLAQR0 call on ILO..IHI with ILOZ = ILO and IHIZ = IHI; otherwise `lahqr`, and when it fails with INFO = KBOT, DLAQR0 on ILO..KBOT (directly for N >= NL = 49, else on H embedded in an NL-by-NL matrix), then the cleared strict lower triangle below the subdiagonal.
*
* @private
* @param {Function} lahqr - DLAHQR (or a replacement)
* @param {string} job - job
* @param {string} compz - compz
* @param {integer} N - order
* @param {integer} ilo - ilo (0-based)
* @param {integer} ihi - ihi (0-based)
* @param {Float64Array} H0 - input matrix
* @param {Float64Array} Z0 - input Z
* @returns {Object} outputs
*/
function expectedDhseqr( lahqr, job, compz, N, ilo, ihi, H0, Z0 ) {
	const wantt = ( job === 'schur' );
	const wantz = ( compz !== 'none' );
	const H = new Float64Array( H0 );
	const Z = new Float64Array( Z0 );
	const WR = new Float64Array( N ).fill( NaN );
	const WI = new Float64Array( N ).fill( NaN );
	let info;
	let kbot;
	let HL;
	let i;
	let j;
	for ( i = 0; i < N; i++ ) {
		if ( i < ilo || i > ihi ) {
			WR[ i ] = H[ i + ( i * N ) ];
			WI[ i ] = 0.0;
		}
	}
	if ( compz === 'initialize' ) {
		Z.fill( 0.0 );
		for ( i = 0; i < N; i++ ) {
			Z[ i + ( i * N ) ] = 1.0;
		}
	}
	if ( N > 75 ) {
		info = dlaqr0( wantt, wantz, N, ilo, ihi, H, 1, N, 0, WR, 1, 0, WI, 1, 0, ilo, ihi, Z, 1, N, 0, new Float64Array( N * N ), 1, 0 );
	} else {
		info = lahqr( wantt, wantz, N, ilo, ihi, H, 1, N, 0, WR, 1, 0, WI, 1, 0, ilo, ihi, Z, 1, N, 0 );
		if ( info > 0 ) {
			kbot = info;
			if ( N >= 49 ) {
				info = dlaqr0( wantt, wantz, N, ilo, kbot - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, ilo, ihi, Z, 1, N, 0, new Float64Array( N * N ), 1, 0 );
			} else {
				HL = new Float64Array( 49 * 49 );
				for ( j = 0; j < N; j++ ) {
					for ( i = 0; i < N; i++ ) {
						HL[ i + ( j * 49 ) ] = H[ i + ( j * N ) ];
					}
				}
				info = dlaqr0( wantt, wantz, 49, ilo, kbot - 1, HL, 1, 49, 0, WR, 1, 0, WI, 1, 0, ilo, ihi, Z, 1, N, 0, new Float64Array( 49 ), 1, 0 );
				if ( wantt || info !== 0 ) {
					for ( j = 0; j < N; j++ ) {
						for ( i = 0; i < N; i++ ) {
							H[ i + ( j * N ) ] = HL[ i + ( j * 49 ) ];
						}
					}
				}
			}
		}
	}
	if ( wantt || info !== 0 ) {
		for ( j = 0; j < N; j++ ) {
			for ( i = j + 2; i < N; i++ ) {
				H[ i + ( j * N ) ] = 0.0;
			}
		}
	}
	return {
		'info': info,
		'H': H,
		'Z': Z,
		'WR': WR,
		'WI': WI
	};
}

/**
* Asserts two `runDhseqr` results are equal bit for bit.
*
* @private
* @param {Object} out - actual
* @param {Object} exp - expected
* @param {string} msg - message
*/
function assertSameBits( out, exp, msg ) {
	const keys = [ 'H', 'Z', 'WR', 'WI' ];
	let k;
	let i;
	assert.strictEqual( out.info, exp.info, msg + ': info' );
	for ( k = 0; k < keys.length; k++ ) {
		for ( i = 0; i < exp[ keys[ k ] ].length; i++ ) {
			if ( !Object.is( out[ keys[ k ] ][ i ], exp[ keys[ k ] ][ i ] ) ) {
				assert.fail( msg + ': ' + keys[ k ] + '[' + i + '] = ' + out[ keys[ k ] ][ i ] + ', expected ' + exp[ keys[ k ] ][ i ] );
			}
		}
	}
}

/**
* Asserts the properties of a DHSEQR Schur factorization with COMPZ = 'initialize': H0 = Z*T*Z^T, Z^T*Z = I, T quasi-triangular in standardized form, (WR,WI) the eigenvalues of T's diagonal blocks, and the eigenvalues outside ilo..ihi the diagonal of H0.
*
* @private
* @param {Object} out - result of `runDhseqr`
* @param {integer} N - order
* @param {integer} ilo - ilo (0-based)
* @param {integer} ihi - ihi (0-based)
* @param {Float64Array} H0 - input matrix
* @param {string} msg - message
*/
function assertSchur( out, N, ilo, ihi, H0, msg ) {
	const T = out.H;
	const Z = out.Z;
	let anorm = 0.0;
	let err = 0.0;
	let orth = 0.0;
	let s;
	let i;
	let j;
	let k;
	let l;
	assert.strictEqual( out.info, 0, msg + ': info' );
	for ( i = 0; i < N * N; i++ ) {
		anorm = Math.max( anorm, Math.abs( H0[ i ] ) );
	}
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			s = 0.0;
			for ( k = 0; k < N; k++ ) {
				for ( l = Math.max( 0, k - 1 ); l < N; l++ ) {
					s += Z[ i + ( k * N ) ] * T[ k + ( l * N ) ] * Z[ j + ( l * N ) ];
				}
			}
			err = Math.max( err, Math.abs( s - H0[ i + ( j * N ) ] ) );
			s = ( i === j ) ? -1.0 : 0.0;
			for ( k = 0; k < N; k++ ) {
				s += Z[ k + ( i * N ) ] * Z[ k + ( j * N ) ];
			}
			orth = Math.max( orth, Math.abs( s ) );
		}
	}
	assert.ok( err <= 1e-13 * N * anorm, msg + ': ||H - Z*T*Z^T|| = ' + err );
	assert.ok( orth <= 1e-13 * N, msg + ': ||Z^T*Z - I|| = ' + orth );
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			assert.strictEqual( T[ i + ( j * N ) ], 0.0, msg + ': T(' + i + ',' + j + ')' );
		}
	}
	for ( i = 0; i < N; i++ ) {
		if ( i < ilo || i > ihi ) {
			assert.strictEqual( out.WR[ i ], H0[ i + ( i * N ) ], msg + ': WR[' + i + '] outside ilo..ihi' );
			assert.strictEqual( out.WI[ i ], 0.0, msg + ': WI[' + i + '] outside ilo..ihi' );
		}
		if ( i + 1 < N && T[ ( i + 1 ) + ( i * N ) ] !== 0.0 ) {
			// Standardized 2x2 block: equal diagonal, off-diagonals of opposite sign, eigenvalues T(i,i) +- i*sqrt(-b*c):
			assert.ok( i + 2 >= N || T[ ( i + 2 ) + ( ( i + 1 ) * N ) ] === 0.0, msg + ': consecutive nonzero subdiagonals at ' + i );
			assert.strictEqual( T[ i + ( i * N ) ], T[ ( i + 1 ) + ( ( i + 1 ) * N ) ], msg + ': 2x2 block diagonal at ' + i );
			assert.ok( T[ i + ( ( i + 1 ) * N ) ] * T[ ( i + 1 ) + ( i * N ) ] < 0.0, msg + ': 2x2 block off-diagonal signs at ' + i );
			s = Math.sqrt( Math.abs( T[ i + ( ( i + 1 ) * N ) ] ) ) * Math.sqrt( Math.abs( T[ ( i + 1 ) + ( i * N ) ] ) );
			assert.strictEqual( out.WR[ i ], T[ i + ( i * N ) ], msg + ': WR[' + i + ']' );
			assert.strictEqual( out.WR[ i + 1 ], T[ i + ( i * N ) ], msg + ': WR[' + ( i + 1 ) + ']' );
			assert.ok( Math.abs( out.WI[ i ] - s ) <= 1e-14 * s && out.WI[ i + 1 ] === -out.WI[ i ], msg + ': WI[' + i + '] = ' + out.WI[ i ] + ', expected ' + s );
			i += 1;
		} else {
			assert.strictEqual( out.WR[ i ], T[ i + ( i * N ) ], msg + ': WR[' + i + ']' );
			assert.strictEqual( out.WI[ i ], 0.0, msg + ': WI[' + i + ']' );
		}
	}
}

/**
* Asserts that COMPZ = 'update' applied the transformations of the COMPZ = 'initialize' run `ref` to rows ilo..ihi of `Z0` only: Z(ilo:ihi,:) = Z0(ilo:ihi,:)*Q and every other row of Z0 unchanged.
*
* @private
* @param {Object} out - result of `runDhseqr` with COMPZ = 'update'
* @param {Object} ref - result of `runDhseqr` with COMPZ = 'initialize' on the same H
* @param {integer} N - order
* @param {integer} ilo - ilo (0-based)
* @param {integer} ihi - ihi (0-based)
* @param {Float64Array} Z0 - input Z
* @param {string} msg - message
*/
function assertUpdated( out, ref, N, ilo, ihi, Z0, msg ) {
	let err = 0.0;
	let s;
	let i;
	let j;
	let k;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			if ( i < ilo || i > ihi ) {
				assert.strictEqual( out.Z[ i + ( j * N ) ], Z0[ i + ( j * N ) ], msg + ': Z(' + i + ',' + j + ') outside ilo..ihi changed' );
				continue;
			}
			s = 0.0;
			for ( k = 0; k < N; k++ ) {
				s += Z0[ i + ( k * N ) ] * ref.Z[ k + ( j * N ) ];
			}
			err = Math.max( err, Math.abs( s - out.Z[ i + ( j * N ) ] ) );
		}
	}
	assert.ok( err <= 1e-12 * N, msg + ': ||Z - Z0*Q|| on rows ilo..ihi = ' + err );
}

test( 'dhseqr: N > NMIN = 75 with 0-based ILO > 0 and IHI < N-1 runs DLAQR0 on ILO..IHI with ILOZ = ILO, IHIZ = IHI (properties, and bit for bit against that call)', function t() {
	const N = 90;
	const ilo = 10;
	const ihi = 68; // NH = 59: one row more takes IPARMQ's NS from 4 to 10
	const H0 = reducedHessenberg( N, ilo, ihi, 1 );
	const Z0 = randomMatrix( N, 2 );
	const jobs = [ 'schur', 'eigenvalues' ];
	const compzs = [ 'initialize', 'update', 'none' ];
	let ref;
	let out;
	let a;
	let b;
	for ( a = 0; a < jobs.length; a++ ) {
		for ( b = 0; b < compzs.length; b++ ) {
			out = runDhseqr( dhseqr, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 );
			assertSameBits( out, expectedDhseqr( dlahqr, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 ), jobs[ a ] + '/' + compzs[ b ] );
		}
	}
	ref = runDhseqr( dhseqr, 'schur', 'initialize', N, ilo, ihi, H0, Z0 );
	assertSchur( ref, N, ilo, ihi, H0, 'schur/initialize' );
	assertUpdated( runDhseqr( dhseqr, 'schur', 'update', N, ilo, ihi, H0, Z0 ), ref, N, ilo, ihi, Z0, 'schur/update' );
});

test( 'dhseqr: when DLAHQR fails for NL = 49 <= N <= NMIN, DLAQR0 finishes rows ILO..KBOT-1 (0-based) and leaves the converged rows, Z rows outside ILO..IHI and the 2x2 block at KBOT alone (stubbed failure)', async function t() {
	const state = {
		'k0': 40
	};
	const stub = failingDlahqr( state );
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dlahqr/lib/base.js': stub
	});
	const N = 60;
	const ilo = 5;
	const ihi = 50;
	const H0 = reducedHessenberg( N, ilo, ihi, 3 );
	const Z0 = randomMatrix( N, 4 );
	const jobs = [ 'schur', 'eigenvalues' ];
	const compzs = [ 'initialize', 'update' ];
	let ref;
	let a;
	let b;
	convergedTail( H0, N, state.k0, ihi );
	for ( a = 0; a < jobs.length; a++ ) {
		for ( b = 0; b < compzs.length; b++ ) {
			assertSameBits( runDhseqr( mod.default, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 ), expectedDhseqr( stub, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 ), jobs[ a ] + '/' + compzs[ b ] );
		}
	}
	ref = runDhseqr( mod.default, 'schur', 'initialize', N, ilo, ihi, H0, Z0 );
	assertSchur( ref, N, ilo, ihi, H0, 'schur/initialize' );
	assert.ok( Math.abs( ref.WI[ state.k0 ] - 1.0 ) <= 1e-15, 'the converged pair 3 +- i keeps its imaginary part: ' + ref.WI[ state.k0 ] );
	assertUpdated( runDhseqr( mod.default, 'schur', 'update', N, ilo, ihi, H0, Z0 ), ref, N, ilo, ihi, Z0, 'schur/update' );
});

test( 'dhseqr: when DLAHQR fails for N < NL = 49, DLAQR0 finishes rows ILO..KBOT-1 (0-based) of H embedded in an NL-by-NL matrix (stubbed failure, stalling cyclic block)', async function t() {
	const state = {
		'k0': 23
	};
	const stub = failingDlahqr( state );
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dlahqr/lib/base.js': stub
	});
	const N = 30;
	const ilo = 3;
	const ihi = 26;
	const H0 = reducedHessenberg( N, ilo, ihi, 5 );
	const Z0 = randomMatrix( N, 6 );
	const jobs = [ 'schur', 'eigenvalues' ];
	const compzs = [ 'initialize', 'update' ];
	let ref;
	let a;
	let b;
	cyclicBlock( H0, N, ilo, state.k0 - 1 );
	convergedTail( H0, N, state.k0, ihi );
	for ( a = 0; a < jobs.length; a++ ) {
		for ( b = 0; b < compzs.length; b++ ) {
			assertSameBits( runDhseqr( mod.default, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 ), expectedDhseqr( stub, jobs[ a ], compzs[ b ], N, ilo, ihi, H0, Z0 ), jobs[ a ] + '/' + compzs[ b ] );
		}
	}
	ref = runDhseqr( mod.default, 'schur', 'initialize', N, ilo, ihi, H0, Z0 );
	assertSchur( ref, N, ilo, ihi, H0, 'schur/initialize' );
	assert.ok( Math.abs( ref.WI[ state.k0 ] - 1.0 ) <= 1e-15, 'the converged pair 3 +- i keeps its imaginary part: ' + ref.WI[ state.k0 ] );
	assertUpdated( runDhseqr( mod.default, 'schur', 'update', N, ilo, ihi, H0, Z0 ), ref, N, ilo, ihi, Z0, 'schur/update' );
});
