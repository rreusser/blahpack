/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
const FLOAT64_SMALLEST_NORMAL = 2.2250738585072014e-308;
import dlag2 from './../lib/strided.js';

// FIXTURES //

import real_eigenvalues_identity_b from './fixtures/real_eigenvalues_identity_b.json' with { type: 'json' };
import complex_eigenvalues from './fixtures/complex_eigenvalues.json' with { type: 'json' };
import diagonal from './fixtures/diagonal.json' with { type: 'json' };
import upper_tri_b from './fixtures/upper_tri_b.json' with { type: 'json' };
import small_b_diagonal from './fixtures/small_b_diagonal.json' with { type: 'json' };
import s1_leq_s2 from './fixtures/s1_leq_s2.json' with { type: 'json' };
import s1_gt_s2 from './fixtures/s1_gt_s2.json' with { type: 'json' };
import large_a from './fixtures/large_a.json' with { type: 'json' };
import negative_eigenvalues from './fixtures/negative_eigenvalues.json' with { type: 'json' };
import pp_gt_abi22 from './fixtures/pp_gt_abi22.json' with { type: 'json' };
import small_a from './fixtures/small_a.json' with { type: 'json' };
import both_b_diag_small from './fixtures/both_b_diag_small.json' with { type: 'json' };
import b_offdiag from './fixtures/b_offdiag.json' with { type: 'json' };
import large_eigenvalue_scaling from './fixtures/large_eigenvalue_scaling.json' with { type: 'json' };
import complex_nontrivial_b from './fixtures/complex_nontrivial_b.json' with { type: 'json' };
import negative_b_diag from './fixtures/negative_b_diag.json' with { type: 'json' };
import b22_small from './fixtures/b22_small.json' with { type: 'json' };
import large_pp from './fixtures/large_pp.json' with { type: 'json' };
import tiny_pp_qq from './fixtures/tiny_pp_qq.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import ascale_gt1_bsize_gt1 from './fixtures/ascale_gt1_bsize_gt1.json' with { type: 'json' };
import wsize_gt1_eigenvalue1 from './fixtures/wsize_gt1_eigenvalue1.json' with { type: 'json' };

// Cases of test/fixtures/dlag2.jsonl printed as hex bit patterns (test/fortran/test_dlag2.f90): A and B column-major, then SCALE1, SCALE2, WR1, WR2, WI.
const BITS_CASES = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlag2.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
}).filter( function hasBits( c ) {
	return c.bits !== void 0;
});


// FUNCTIONS //

/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Returns the IEEE 754 bit pattern of a double as 16 hex digits.
*
* @private
* @param {number} x - value
* @returns {string} hex digits
*/
function toHex( x ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setFloat64( 0, x );
	return v.getBigUint64( 0 ).toString( 16 ).toUpperCase().padStart( 16, '0' );
}

/**
* Runs dlag2 on the inputs of a bit-pattern fixture case and asserts every output matches gfortran bit for bit.
*
* @private
* @param {string} name - fixture case name
*/
function checkBitsCase( name ) {
	const labels = [ 'scale1', 'scale2', 'wr1', 'wr2', 'wi' ];
	const tc = BITS_CASES.find( function byName( c ) {
		return c.name === name;
	});
	const x = tc.bits.map( fromHex );
	const out = [ 0, 1, 2, 3, 4 ].map( function alloc() {
		return new Float64Array( [ 12345.0 ] );
	});
	let k;
	dlag2( new Float64Array( x.slice( 0, 4 ) ), 1, 2, 0, new Float64Array( x.slice( 4, 8 ) ), 1, 2, 0, FLOAT64_SMALLEST_NORMAL, out[ 0 ], out[ 1 ], out[ 2 ], out[ 3 ], out[ 4 ] );
	for ( k = 0; k < 5; k++ ) {
		assert.ok( Object.is( out[ k ][ 0 ], x[ 8 + k ] ), name + ': ' + labels[ k ] + ': expected ' + tc.bits[ 8 + k ] + ', got ' + toHex( out[ k ][ 0 ] ) );
	}
}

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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Helper to call dlag2 with column-major 2x2 matrices.
*
* @private
* @param {Array} aVals - [a11, a21, a12, a22] column-major
* @param {Array} bVals - [b11, b21, b12, b22] column-major
* @param {number} safmin - safe minimum
* @returns {Object} result with scale1, scale2, wr1, wr2, wi
*/
function callDlag2( aVals, bVals, safmin ) {
	const scale1 = new Float64Array( 1 );
	const scale2 = new Float64Array( 1 );
	const wr1 = new Float64Array( 1 );
	const wr2 = new Float64Array( 1 );
	const wi = new Float64Array( 1 );
	const A = new Float64Array( aVals );
	const B = new Float64Array( bVals );
	dlag2( A, 1, 2, 0, B, 1, 2, 0, safmin, scale1, scale2, wr1, wr2, wi );
	return {
		'scale1': scale1[ 0 ],
		'scale2': scale2[ 0 ],
		'wr1': wr1[ 0 ],
		'wr2': wr2[ 0 ],
		'wi': wi[ 0 ]
	};
}

const SAFMIN = FLOAT64_SMALLEST_NORMAL;

// TESTS //

test( 'dlag2 is a function', function t() {
	assert.equal( typeof dlag2, 'function' );
});

test( 'dlag2: real_eigenvalues_identity_B', function t() {
	const result = callDlag2([ 4.0, 2.0, 1.0, 3.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = real_eigenvalues_identity_b;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi should be zero for real eigenvalues' );
});

test( 'dlag2: complex_eigenvalues', function t() {
	const result = callDlag2([ 1.0, 2.0, -5.0, 1.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = complex_eigenvalues;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assertClose( result.wi, tc.wi, 1e-14, 'wi' );
	assert.ok( result.wi > 0.0, 'wi should be positive for complex eigenvalues' );
});

test( 'dlag2: diagonal', function t() {
	const result = callDlag2([ 5.0, 0.0, 0.0, 3.0 ], [ 2.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = diagonal;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: upper_tri_B', function t() {
	const result = callDlag2([ 3.0, 1.0, 1.0, 2.0 ], [ 2.0, 0.0, 1.0, 3.0 ], SAFMIN);
	const tc = upper_tri_b;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: small_B_diagonal', function t() {
	const result = callDlag2([ 1.0, 1.0, 1.0, 1.0 ], [ 1.0e-200, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = small_b_diagonal;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-10, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: s1_leq_s2', function t() {
	const result = callDlag2([ 0.1, 2.0, 3.0, 5.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = s1_leq_s2;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: s1_gt_s2', function t() {
	const result = callDlag2([ 10.0, 1.0, 1.0, 0.5 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = s1_gt_s2;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: large_A', function t() {
	const result = callDlag2([ 1.0e100, 2.0e100, 3.0e100, 4.0e100 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = large_a;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: negative_eigenvalues', function t() {
	const result = callDlag2([ -2.0, 1.0, 1.0, -3.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = negative_eigenvalues;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: pp_gt_abi22', function t() {
	const result = callDlag2([ 6.0, 0.1, 1.0, 2.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = pp_gt_abi22;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: small_A', function t() {
	const result = callDlag2([ 1.0e-200, 2.0e-200, 3.0e-200, 4.0e-200 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = small_a;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: both_B_diag_small', function t() {
	const result = callDlag2([ 1.0, 0.5, 0.5, 1.0 ], [ 1.0e-200, 0.0, 0.0, 1.0e-200 ], SAFMIN);
	const tc = both_b_diag_small;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: B_offdiag', function t() {
	const result = callDlag2([ 2.0, 0.0, 0.0, 3.0 ], [ 1.0, 0.0, 0.5, 1.0 ], SAFMIN);
	const tc = b_offdiag;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: large_eigenvalue_scaling', function t() {
	const result = callDlag2([ 1.0e150, 0.0, 0.0, 2.0e150 ], [ 1.0e-10, 0.0, 0.0, 1.0e-10 ], SAFMIN);
	const tc = large_eigenvalue_scaling;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: complex_nontrivial_B', function t() {
	const result = callDlag2([ 1.0, 3.0, -2.0, 1.0 ], [ 2.0, 0.0, 1.0, 2.0 ], SAFMIN);
	const tc = complex_nontrivial_b;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assertClose( result.wi, tc.wi, 1e-14, 'wi' );
});

test( 'dlag2: negative_B_diag', function t() {
	const result = callDlag2([ 3.0, 1.0, 1.0, 2.0 ], [ -1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = negative_b_diag;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: b22_small', function t() {
	const result = callDlag2([ 2.0, 1.0, 1.0, 3.0 ], [ 1.0, 0.0, 0.0, 1.0e-200 ], SAFMIN);
	const tc = b22_small;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-10, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: large_pp', function t() {
	const result = callDlag2([ 1.0, 0.0, 0.0, 1.0 ], [ 1.0e-155, 0.0, 0.0, 1.0e-155 ], SAFMIN);
	const tc = large_pp;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: tiny_pp_qq', function t() {
	const result = callDlag2([ 1.0e-200, 1.0e-200, 1.0e-200, 1.0e-200 ], [ 1.0, 0.0, 1.0, 1.0 ], SAFMIN);
	const tc = tiny_pp_qq;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: identity', function t() {
	const result = callDlag2([ 1.0, 0.0, 0.0, 1.0 ], [ 1.0, 0.0, 0.0, 1.0 ], SAFMIN);
	const tc = identity;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: ascale_gt1_bsize_gt1', function t() {
	const result = callDlag2([ 0.4, 0.0, 0.0, 0.3 ], [ 2.0, 0.0, 0.0, 3.0 ], SAFMIN);
	const tc = ascale_gt1_bsize_gt1;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: wsize_gt1_eigenvalue1', function t() {
	const result = callDlag2([ 1.0, 0.0, 0.0, 0.5 ], [ 1.0e-100, 0.0, 0.0, 1.0e-100 ], SAFMIN);
	const tc = wsize_gt1_eigenvalue1;
	assertClose( result.scale1, tc.scale1, 1e-14, 'scale1' );
	assertClose( result.scale2, tc.scale2, 1e-14, 'scale2' );
	assertClose( result.wr1, tc.wr1, 1e-14, 'wr1' );
	assertClose( result.wr2, tc.wr2, 1e-14, 'wr2' );
	assert.equal( result.wi, tc.wi, 'wi' );
});

test( 'dlag2: supports non-unit strides', function t() {
	const scale1 = new Float64Array( 1 );
	const scale2 = new Float64Array( 1 );
	const wr1 = new Float64Array( 1 );
	const wr2 = new Float64Array( 1 );
	const wi = new Float64Array( 1 );

	const A = new Float64Array( [ 4.0, -1.0, 2.0, -1.0, 1.0, -1.0, 3.0, -1.0 ] );
	const B = new Float64Array( [ 1.0, -1.0, 0.0, -1.0, 0.0, -1.0, 1.0, -1.0 ] );
	dlag2( A, 2, 4, 0, B, 2, 4, 0, SAFMIN, scale1, scale2, wr1, wr2, wi );
	const tc = real_eigenvalues_identity_b;
	assertClose( scale1[ 0 ], tc.scale1, 1e-14, 'scale1' );
	assertClose( scale2[ 0 ], tc.scale2, 1e-14, 'scale2' );
	assertClose( wr1[ 0 ], tc.wr1, 1e-14, 'wr1' );
	assertClose( wr2[ 0 ], tc.wr2, 1e-14, 'wr2' );
	assert.equal( wi[ 0 ], tc.wi, 'wi' );
});

test( 'dlag2: supports offsets', function t() {
	const scale1 = new Float64Array( 1 );
	const scale2 = new Float64Array( 1 );
	const wr1 = new Float64Array( 1 );
	const wr2 = new Float64Array( 1 );
	const wi = new Float64Array( 1 );

	const A = new Float64Array( [ -1.0, -1.0, 4.0, 2.0, 1.0, 3.0 ] );
	const B = new Float64Array( [ -1.0, -1.0, 1.0, 0.0, 0.0, 1.0 ] );
	dlag2( A, 1, 2, 2, B, 1, 2, 2, SAFMIN, scale1, scale2, wr1, wr2, wi );
	const tc = real_eigenvalues_identity_b;
	assertClose( scale1[ 0 ], tc.scale1, 1e-14, 'scale1' );
	assertClose( scale2[ 0 ], tc.scale2, 1e-14, 'scale2' );
	assertClose( wr1[ 0 ], tc.wr1, 1e-14, 'wr1' );
	assertClose( wr2[ 0 ], tc.wr2, 1e-14, 'wr2' );
	assert.equal( wi[ 0 ], tc.wi, 'wi' );
});

test( 'dlag2: B11 = -0 is perturbed to SIGN( BMIN, -0 ) = -BMIN (ticket 0153)', function t() {
	checkBitsCase( 'b11_neg_zero' );
});

test( 'dlag2: B22 = -0 is perturbed to SIGN( BMIN, -0 ) = -BMIN (ticket 0153)', function t() {
	checkBitsCase( 'b22_neg_zero' );
});

test( 'dlag2: SUM = PP + SIGN( R, PP ) and DIFF = PP - SIGN( R, PP ) with PP = -0 (ticket 0153)', function t() {
	checkBitsCase( 'pp_neg_zero' );
});

test( 'dlag2: HALF*|WBIG| equal to |WSMALL| keeps WSMALL = SHIFT + DIFF', function t() {
	checkBitsCase( 'wsmall_half_wbig' );
});

test( 'dlag2: WSIZE > 1 for the first eigenvalue scales SCALE1', function t() {
	checkBitsCase( 'wsize_gt1_scale1' );
});

test( 'dlag2: WSIZE > 1 for the real second eigenvalue scales SCALE2', function t() {
	checkBitsCase( 'wsize_gt1_scale2' );
});
