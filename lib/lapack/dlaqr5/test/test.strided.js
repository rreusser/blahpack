/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqr5 from './../lib/strided.js';

// FIXTURES //

import _6x6_2shifts_wantt_wantz from './fixtures/6x6_2shifts_wantt_wantz.json' with { type: 'json' };
import _8x8_4shifts_kacc22_1 from './fixtures/8x8_4shifts_kacc22_1.json' with { type: 'json' };
import _6x6_no_wantt_no_wantz from './fixtures/6x6_no_wantt_no_wantz.json' with { type: 'json' };
import nshfts_0_noop from './fixtures/nshfts_0_noop.json' with { type: 'json' };
import ktop_eq_kbot_noop from './fixtures/ktop_eq_kbot_noop.json' with { type: 'json' };
import _6x6_4shifts_kacc22_2 from './fixtures/6x6_4shifts_kacc22_2.json' with { type: 'json' };
import _6x6_partial_sweep from './fixtures/6x6_partial_sweep.json' with { type: 'json' };
import _8x8_4shifts_kacc22_0 from './fixtures/8x8_4shifts_kacc22_0.json' with { type: 'json' };
import _4x4_2shifts_kacc22_1 from './fixtures/4x4_2shifts_kacc22_1.json' with { type: 'json' };
import _6x6_4shifts_bmp22 from './fixtures/6x6_4shifts_bmp22.json' with { type: 'json' };
import _6x6_shuffle_shifts from './fixtures/6x6_shuffle_shifts.json' with { type: 'json' };
import _8x8_5shifts_odd from './fixtures/8x8_5shifts_odd.json' with { type: 'json' };
import vigilant_bmp22_1 from './fixtures/vigilant_bmp22_1.json' with { type: 'json' };
import vigilant_bmp22_2 from './fixtures/vigilant_bmp22_2.json' with { type: 'json' };
import vigilant_bmp22_3 from './fixtures/vigilant_bmp22_3.json' with { type: 'json' };
import vigilant_bmp22_4 from './fixtures/vigilant_bmp22_4.json' with { type: 'json' };
import vigilant_chain_1 from './fixtures/vigilant_chain_1.json' with { type: 'json' };
import vigilant_chain_2 from './fixtures/vigilant_chain_2.json' with { type: 'json' };
import vigilant_chain_3 from './fixtures/vigilant_chain_3.json' with { type: 'json' };
import vigilant_chain_4 from './fixtures/vigilant_chain_4.json' with { type: 'json' };
import tt_real_ns2 from './fixtures/tt_real_ns2.json' with { type: 'json' };
import tt_cplx_ns2 from './fixtures/tt_cplx_ns2.json' with { type: 'json' };
import tt_real_ns4_kacc22_2 from './fixtures/tt_real_ns4_kacc22_2.json' with { type: 'json' };
import tt_real_ns4_kacc22_1_nott from './fixtures/tt_real_ns4_kacc22_1_nott.json' with { type: 'json' };
import tt_real_ns2_ktop1 from './fixtures/tt_real_ns2_ktop1.json' with { type: 'json' };
import collapse_real_ns2 from './fixtures/collapse_real_ns2.json' with { type: 'json' };
import collapse_cplx_ns2 from './fixtures/collapse_cplx_ns2.json' with { type: 'json' };
import collapse_real_ns4_kacc22_1 from './fixtures/collapse_real_ns4_kacc22_1.json' with { type: 'json' };
import collapse_real_ns4_kacc22_2 from './fixtures/collapse_real_ns4_kacc22_2.json' with { type: 'json' };
import zerodiag_1 from './fixtures/zerodiag_1.json' with { type: 'json' };
import zerodiag_2 from './fixtures/zerodiag_2.json' with { type: 'json' };
import zerodiag_3 from './fixtures/zerodiag_3.json' with { type: 'json' };
import zerodiag_4 from './fixtures/zerodiag_4.json' with { type: 'json' };
import zerodiag_5 from './fixtures/zerodiag_5.json' with { type: 'json' };
import zerodiag_6 from './fixtures/zerodiag_6.json' with { type: 'json' };
import collapse_underflow from './fixtures/collapse_underflow.json' with { type: 'json' };
import collapse_window from './fixtures/collapse_window.json' with { type: 'json' };

// FUNCTIONS //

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
	let relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
	}
}

/**
* ColMajor.
*
* @private
* @param {*} N - N
* @param {*} entries - entries
* @returns {*} result
*/
function colMajor( N, entries ) {
	let key, row, col;
	const A = new Float64Array( N * N );
	for ( key in entries ) {
		row = parseInt( key.split( ',' )[ 0 ], 10 ) - 1;
		col = parseInt( key.split( ',' )[ 1 ], 10 ) - 1;
		A[ col * N + row ] = entries[ key ];
	}
	return A;
}

/**
* Eye.
*
* @private
* @param {*} N - N
* @returns {*} result
*/
function eye( N ) {
	const A = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		A[ i * N + i ] = 1.0;
	}
	return A;
}

/**
* Run.
*
* @private
* @param {*} wantt - wantt
* @param {*} wantz - wantz
* @param {*} kacc22 - kacc22
* @param {*} N - N
* @param {*} ktop - ktop
* @param {*} kbot - kbot
* @param {*} nshfts - nshfts
* @param {*} SR - SR
* @param {*} SI - SI
* @param {*} H - H
* @param {*} iloz - iloz
* @param {*} ihiz - ihiz
* @param {*} Z - Z
*/
function run( wantt, wantz, kacc22, N, ktop, kbot, nshfts, SR, SI, H, iloz, ihiz, Z ) { // eslint-disable-line max-len
	const nbmps = ( nshfts / 2 ) | 0;
	const kdu = 4 * nbmps;
	const nh = N;
	const nv = N;
	const WV = new Float64Array( Math.max( nv, 1 ) * Math.max( 2 * nshfts, 1 ) );
	const WH = new Float64Array( Math.max( 2 * nshfts, 1 ) * Math.max( nh, 1 ) );
	const V = new Float64Array( 3 * ( nshfts + 2 ) );
	const U = new Float64Array( Math.max( kdu, 1 ) * Math.max( kdu, 1 ) );

	dlaqr5( wantt, wantz, kacc22, N, ktop, kbot, nshfts, SR, 1, 0, SI, 1, 0, H, 1, N, 0, iloz, ihiz, Z, 1, N, 0, V, 1, 3, 0, U, 1, Math.max( kdu, 1 ), 0, nv, WV, 1, Math.max( nv, 1 ), 0, nh, WH, 1, Math.max( 2 * nshfts, 1 ), 0 );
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
* Builds the vigilant-deflation test matrix: upper triangular apart from `H(3,2) = h * 2^-52` (1-based), with `H(2,2) = a`, `H(2,3) = b`, `H(3,3) = d`.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {number} a - H(2,2)
* @param {number} b - H(2,3)
* @param {number} d - H(3,3)
* @param {number} h - H(3,2) in units of 2^-52
* @returns {Float64Array} matrix (column-major)
*/
function vigilantMatrix( N, a, b, d, h ) {
	const H = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			H[ i + ( j * N ) ] = 1.0 + ( 0.25 * ( ( i + ( 2 * j ) ) % 5 ) );
		}
	}
	H[ 1 + N ] = a;
	H[ 1 + ( 2 * N ) ] = b;
	H[ 2 + ( 2 * N ) ] = d;
	H[ 2 + N ] = h * Math.pow( 2.0, -52 );
	return H;
}

/**
* Builds the shift-sensitivity test matrix: `H(i,j) = 0.5 + mod(3i+7j, 11)/8` (1-based) on and above the subdiagonal.
*
* @private
* @param {NonNegativeInteger} N - order
* @returns {Float64Array} matrix (column-major)
*/
function shiftMatrix( N ) {
	const H = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= Math.min( j + 1, N ); i++ ) {
			H[ ( i - 1 ) + ( ( j - 1 ) * N ) ] = 0.5 + ( 0.125 * ( ( ( 3 * i ) + ( 7 * j ) ) % 11 ) );
		}
	}
	return H;
}

/**
* Asserts that an array matches a reference fixture: nonzero entries to a relative tolerance, zero entries exactly (including the sign of zero).
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {number} tol - relative tolerance for nonzero entries
* @param {string} msg - assertion message
*/
function assertMatchesFixture( actual, expected, tol, msg ) {
	let relErr;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( expected[ i ] === 0.0 ) {
			assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + ( Object.is( expected[ i ], -0.0 ) ? '-0' : '0' ) + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) ); // eslint-disable-line max-len
		} else {
			relErr = Math.abs( actual[ i ] - expected[ i ] ) / Math.abs( expected[ i ] );
			assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
		}
	}
}

/**
* Runs dlaqr5 on the inputs recorded in a fixture (`H0`, `Z0`, `SR0`, `SI0` and the 1-based scalar arguments) and checks every output against the fixture.
*
* @private
* @param {Object} tc - fixture
*/
function checkFixtureCase( tc ) {
	const nbmps = ( tc.nshfts / 2 ) | 0;
	const kdu = Math.max( 4 * nbmps, 1 );
	const ldwh = Math.max( 2 * tc.nshfts, 1 );
	const N = tc.N;
	const H = new Float64Array( tc.H0 );
	const Z = new Float64Array( tc.Z0 );
	const SR = new Float64Array( tc.SR0 );
	const SI = new Float64Array( tc.SI0 );
	const V = new Float64Array( 3 * Math.max( nbmps, 1 ) );
	const U = new Float64Array( kdu * kdu );
	const WV = new Float64Array( tc.nv * ldwh );
	const WH = new Float64Array( ldwh * tc.nh );
	dlaqr5( tc.wantt === 1, tc.wantz === 1, tc.kacc22, N, tc.ktop - 1, tc.kbot - 1, tc.nshfts, SR, 1, 0, SI, 1, 0, H, 1, N, 0, tc.iloz - 1, tc.ihiz - 1, Z, 1, N, 0, V, 1, 3, 0, U, 1, kdu, 0, tc.nv, WV, 1, tc.nv, 0, tc.nh, WH, 1, ldwh, 0 ); // eslint-disable-line max-len
	assertMatchesFixture( H, tc.H, 1e-14, tc.name + ': H' );
	assertMatchesFixture( Z, tc.Z, 1e-14, tc.name + ': Z' );
	assertMatchesFixture( SR, tc.SR, 0.0, tc.name + ': SR' );
	assertMatchesFixture( SI, tc.SI, 0.0, tc.name + ': SI' );
}

// TESTS //

test( 'dlaqr5: 6x6_2shifts_wantt_wantz', function t() {

	const tc = _6x6_2shifts_wantt_wantz;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 4.0,
		'1,2': 3.0,
		'1,3': 2.0,
		'1,4': 1.0,
		'1,5': 0.5,
		'1,6': 0.25,
		'2,1': 1.0,
		'2,2': 3.0,
		'2,3': 2.5,
		'2,4': 1.5,
		'2,5': 0.8,
		'2,6': 0.4,
		'3,2': 1.5,
		'3,3': 2.0,
		'3,4': 1.0,
		'3,5': 0.7,
		'3,6': 0.3,
		'4,3': 0.8,
		'4,4': 1.5,
		'4,5': 0.6,
		'4,6': 0.2,
		'5,4': 0.5,
		'5,5': 1.0,
		'5,6': 0.5,
		'6,5': 0.3,
		'6,6': 0.5
	});
	const Z = eye( N );
	const SR = new Float64Array([ 2.0, 2.0 ]);
	const SI = new Float64Array([ 0.5, -0.5 ]);
	run( true, true, 0, N, 0, 5, 2, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
	assertArrayClose( toArray( SR ), tc.SR, 1e-14, 'SR' );
	assertArrayClose( toArray( SI ), tc.SI, 1e-14, 'SI' );
});

test( 'dlaqr5: 8x8_4shifts_kacc22_1', function t() {

	const tc = _8x8_4shifts_kacc22_1;
	const N = 8;
	const H = colMajor( N, {
		'1,1': 10.0,
		'1,2': 2.0,
		'1,3': 1.0,
		'1,4': 0.5,
		'1,5': 0.3,
		'1,6': 0.2,
		'1,7': 0.1,
		'1,8': 0.05, // eslint-disable-line max-len
		'2,1': 3.0,
		'2,2': 9.0,
		'2,3': 2.0,
		'2,4': 1.0,
		'2,5': 0.4,
		'2,6': 0.3,
		'2,7': 0.2,
		'2,8': 0.1, // eslint-disable-line max-len
		'3,2': 2.5,
		'3,3': 8.0,
		'3,4': 1.5,
		'3,5': 0.5,
		'3,6': 0.4,
		'3,7': 0.3,
		'3,8': 0.15, // eslint-disable-line max-len
		'4,3': 2.0,
		'4,4': 7.0,
		'4,5': 1.0,
		'4,6': 0.5,
		'4,7': 0.4,
		'4,8': 0.2,
		'5,4': 1.5,
		'5,5': 6.0,
		'5,6': 1.0,
		'5,7': 0.5,
		'5,8': 0.3,
		'6,5': 1.0,
		'6,6': 5.0,
		'6,7': 0.8,
		'6,8': 0.4,
		'7,6': 0.8,
		'7,7': 4.0,
		'7,8': 0.6,
		'8,7': 0.5,
		'8,8': 3.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 5.0, 5.0, 3.0, 3.0 ]);
	const SI = new Float64Array([ 1.0, -1.0, 0.5, -0.5 ]);
	run( true, true, 1, N, 0, 7, 4, SR, SI, H, 0, 7, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
	assertArrayClose( toArray( SR ), tc.SR, 1e-14, 'SR' );
	assertArrayClose( toArray( SI ), tc.SI, 1e-14, 'SI' );
});

test( 'dlaqr5: 6x6_no_wantt_no_wantz', function t() {

	const tc = _6x6_no_wantt_no_wantz;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 4.0,
		'1,2': 3.0,
		'1,3': 2.0,
		'1,4': 1.0,
		'1,5': 0.5,
		'1,6': 0.25,
		'2,1': 1.0,
		'2,2': 3.0,
		'2,3': 2.5,
		'2,4': 1.5,
		'2,5': 0.8,
		'2,6': 0.4,
		'3,2': 1.5,
		'3,3': 2.0,
		'3,4': 1.0,
		'3,5': 0.7,
		'3,6': 0.3,
		'4,3': 0.8,
		'4,4': 1.5,
		'4,5': 0.6,
		'4,6': 0.2,
		'5,4': 0.5,
		'5,5': 1.0,
		'5,6': 0.5,
		'6,5': 0.3,
		'6,6': 0.5
	});
	const Z = new Float64Array( N * N );
	const SR = new Float64Array([ 2.0, 2.0 ]);
	const SI = new Float64Array([ 0.5, -0.5 ]);
	run( false, false, 0, N, 0, 5, 2, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
});

test( 'dlaqr5: nshfts_0_noop', function t() {

	const tc = nshfts_0_noop;
	const N = 4;
	const H = colMajor( N, {
		'1,1': 4.0,
		'1,2': 1.0,
		'1,3': 0.5,
		'1,4': 0.25,
		'2,1': 2.0,
		'2,2': 3.0,
		'2,3': 1.0,
		'2,4': 0.5,
		'3,2': 1.5,
		'3,3': 2.0,
		'3,4': 0.8,
		'4,3': 1.0,
		'4,4': 1.0
	});
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( 4 );
	const SI = new Float64Array( 4 );
	dlaqr5( true, true, 0, N, 0, 3, 0, SR, 1, 0, SI, 1, 0, H, 1, N, 0, 0, 3, Z, 1, N, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, N, new Float64Array( 1 ), 1, 1, 0, N, new Float64Array( 1 ), 1, 1, 0 );
	assertArrayClose( toArray( H ), tc.H, 1e-14, 'H' );
});

test( 'dlaqr5: ktop_eq_kbot_noop', function t() {

	const tc = ktop_eq_kbot_noop;
	const N = 4;
	const H = colMajor( N, {
		'1,1': 4.0,
		'1,2': 1.0,
		'1,3': 0.5,
		'1,4': 0.25,
		'2,1': 2.0,
		'2,2': 3.0,
		'2,3': 1.0,
		'2,4': 0.5,
		'3,2': 1.5,
		'3,3': 2.0,
		'3,4': 0.8,
		'4,3': 1.0,
		'4,4': 1.0
	});
	const Z = new Float64Array( N * N );
	const SR = new Float64Array([ 2.0, 1.0 ]);
	const SI = new Float64Array([ 0.0, 0.0 ]);
	dlaqr5( true, true, 0, N, 2, 2, 2, SR, 1, 0, SI, 1, 0, H, 1, N, 0, 0, 3, Z, 1, N, 0, new Float64Array( 6 ), 1, 3, 0, new Float64Array( 16 ), 1, 4, 0, N, new Float64Array( 16 ), 1, 4, 0, N, new Float64Array( 16 ), 1, 4, 0 );
	assertArrayClose( toArray( H ), tc.H, 1e-14, 'H' );
});

test( 'dlaqr5: 6x6_4shifts_kacc22_2', function t() {

	const tc = _6x6_4shifts_kacc22_2;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 6.0,
		'1,2': 2.0,
		'1,3': 1.5,
		'1,4': 1.0,
		'1,5': 0.5,
		'1,6': 0.3,
		'2,1': 2.0,
		'2,2': 5.0,
		'2,3': 2.0,
		'2,4': 1.5,
		'2,5': 0.8,
		'2,6': 0.4,
		'3,2': 1.8,
		'3,3': 4.0,
		'3,4': 1.0,
		'3,5': 0.6,
		'3,6': 0.35,
		'4,3': 1.2,
		'4,4': 3.0,
		'4,5': 0.9,
		'4,6': 0.5,
		'5,4': 0.7,
		'5,5': 2.0,
		'5,6': 0.6,
		'6,5': 0.4,
		'6,6': 1.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 4.0, 4.0, 2.0, 1.0 ]);
	const SI = new Float64Array([ 1.0, -1.0, 0.0, 0.0 ]);
	run( true, true, 2, N, 0, 5, 4, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
	assertArrayClose( toArray( SR ), tc.SR, 1e-14, 'SR' );
	assertArrayClose( toArray( SI ), tc.SI, 1e-14, 'SI' );
});

test( 'dlaqr5: 6x6_partial_sweep', function t() {

	const tc = _6x6_partial_sweep;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 5.0,
		'1,2': 1.0,
		'1,3': 0.5,
		'1,4': 0.3,
		'1,5': 0.2,
		'1,6': 0.1,
		'2,1': 0.0,
		'2,2': 4.0,
		'2,3': 2.0,
		'2,4': 1.0,
		'2,5': 0.5,
		'2,6': 0.3,
		'3,2': 1.5,
		'3,3': 3.0,
		'3,4': 1.5,
		'3,5': 0.7,
		'3,6': 0.4,
		'4,3': 1.0,
		'4,4': 2.0,
		'4,5': 1.0,
		'4,6': 0.5,
		'5,4': 0.8,
		'5,5': 1.5,
		'5,6': 0.6,
		'6,5': 0.0,
		'6,6': 1.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 3.0, 2.0 ]);
	const SI = new Float64Array([ 0.0, 0.0 ]);
	run( true, true, 0, N, 1, 4, 2, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
});

test( 'dlaqr5: 8x8_4shifts_kacc22_0', function t() {

	const tc = _8x8_4shifts_kacc22_0;
	const N = 8;
	const H = colMajor( N, {
		'1,1': 10.0,
		'1,2': 2.0,
		'1,3': 1.0,
		'1,4': 0.5,
		'1,5': 0.3,
		'1,6': 0.2,
		'1,7': 0.1,
		'1,8': 0.05, // eslint-disable-line max-len
		'2,1': 3.0,
		'2,2': 9.0,
		'2,3': 2.0,
		'2,4': 1.0,
		'2,5': 0.4,
		'2,6': 0.3,
		'2,7': 0.2,
		'2,8': 0.1, // eslint-disable-line max-len
		'3,2': 2.5,
		'3,3': 8.0,
		'3,4': 1.5,
		'3,5': 0.5,
		'3,6': 0.4,
		'3,7': 0.3,
		'3,8': 0.15, // eslint-disable-line max-len
		'4,3': 2.0,
		'4,4': 7.0,
		'4,5': 1.0,
		'4,6': 0.5,
		'4,7': 0.4,
		'4,8': 0.2,
		'5,4': 1.5,
		'5,5': 6.0,
		'5,6': 1.0,
		'5,7': 0.5,
		'5,8': 0.3,
		'6,5': 1.0,
		'6,6': 5.0,
		'6,7': 0.8,
		'6,8': 0.4,
		'7,6': 0.8,
		'7,7': 4.0,
		'7,8': 0.6,
		'8,7': 0.5,
		'8,8': 3.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 5.0, 5.0, 3.0, 3.0 ]);
	const SI = new Float64Array([ 1.0, -1.0, 0.5, -0.5 ]);
	run( true, true, 0, N, 0, 7, 4, SR, SI, H, 0, 7, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
});

test( 'dlaqr5: 4x4_2shifts_kacc22_1', function t() {

	const tc = _4x4_2shifts_kacc22_1;
	const N = 4;
	const H = colMajor( N, {
		'1,1': 4.0,
		'1,2': 1.0,
		'1,3': 0.5,
		'1,4': 0.25,
		'2,1': 2.0,
		'2,2': 3.0,
		'2,3': 1.0,
		'2,4': 0.5,
		'3,2': 1.5,
		'3,3': 2.0,
		'3,4': 0.8,
		'4,3': 1.0,
		'4,4': 1.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 2.5, 2.5 ]);
	const SI = new Float64Array([ 0.5, -0.5 ]);
	run( true, true, 1, N, 0, 3, 2, SR, SI, H, 0, 3, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
});

test( 'dlaqr5: 6x6_4shifts_bmp22', function t() {

	const tc = _6x6_4shifts_bmp22;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 5.0,
		'1,2': 2.0,
		'1,3': 1.0,
		'1,4': 0.5,
		'1,5': 0.3,
		'1,6': 0.2,
		'2,1': 1.5,
		'2,2': 4.0,
		'2,3': 1.5,
		'2,4': 0.8,
		'2,5': 0.4,
		'2,6': 0.3,
		'3,2': 1.0,
		'3,3': 3.0,
		'3,4': 1.0,
		'3,5': 0.5,
		'3,6': 0.2,
		'4,3': 0.8,
		'4,4': 2.0,
		'4,5': 0.6,
		'4,6': 0.3,
		'5,4': 0.4,
		'5,5': 1.5,
		'5,6': 0.5,
		'6,5': 0.3,
		'6,6': 0.8
	});
	const Z = eye( N );
	const SR = new Float64Array([ 3.5, 3.5, 1.5, 1.0 ]);
	const SI = new Float64Array([ 0.5, -0.5, 0.0, 0.0 ]);
	run( true, true, 0, N, 0, 5, 4, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
});

test( 'dlaqr5: 6x6_shuffle_shifts', function t() {

	const tc = _6x6_shuffle_shifts;
	const N = 6;
	const H = colMajor( N, {
		'1,1': 5.0,
		'1,2': 2.0,
		'1,3': 1.0,
		'1,4': 0.5,
		'1,5': 0.3,
		'1,6': 0.2,
		'2,1': 1.5,
		'2,2': 4.0,
		'2,3': 1.5,
		'2,4': 0.8,
		'2,5': 0.4,
		'2,6': 0.3,
		'3,2': 1.0,
		'3,3': 3.0,
		'3,4': 1.0,
		'3,5': 0.5,
		'3,6': 0.2,
		'4,3': 0.8,
		'4,4': 2.0,
		'4,5': 0.6,
		'4,6': 0.3,
		'5,4': 0.4,
		'5,5': 1.5,
		'5,6': 0.5,
		'6,5': 0.3,
		'6,6': 0.8
	});
	const Z = eye( N );
	const SR = new Float64Array([ 1.0, 3.5, 3.5, 1.5 ]);
	const SI = new Float64Array([ 0.0, 0.5, -0.5, 0.0 ]);
	run( true, true, 0, N, 0, 5, 4, SR, SI, H, 0, 5, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-12, 'Z' );
	assertArrayClose( toArray( SR ), tc.SR, 1e-14, 'SR' );
	assertArrayClose( toArray( SI ), tc.SI, 1e-14, 'SI' );
});

test( 'dlaqr5: 8x8_5shifts_odd', function t() {

	const tc = _8x8_5shifts_odd;
	const N = 8;
	const H = colMajor( N, {
		'1,1': 10.0,
		'1,2': 2.0,
		'1,3': 1.0,
		'1,4': 0.5,
		'1,5': 0.3,
		'1,6': 0.2,
		'1,7': 0.1,
		'1,8': 0.05, // eslint-disable-line max-len
		'2,1': 3.0,
		'2,2': 9.0,
		'2,3': 2.0,
		'2,4': 1.0,
		'2,5': 0.4,
		'2,6': 0.3,
		'2,7': 0.2,
		'2,8': 0.1, // eslint-disable-line max-len
		'3,2': 2.5,
		'3,3': 8.0,
		'3,4': 1.5,
		'3,5': 0.5,
		'3,6': 0.4,
		'3,7': 0.3,
		'3,8': 0.15, // eslint-disable-line max-len
		'4,3': 2.0,
		'4,4': 7.0,
		'4,5': 1.0,
		'4,6': 0.5,
		'4,7': 0.4,
		'4,8': 0.2,
		'5,4': 1.5,
		'5,5': 6.0,
		'5,6': 1.0,
		'5,7': 0.5,
		'5,8': 0.3,
		'6,5': 1.0,
		'6,6': 5.0,
		'6,7': 0.8,
		'6,8': 0.4,
		'7,6': 0.8,
		'7,7': 4.0,
		'7,8': 0.6,
		'8,7': 0.5,
		'8,8': 3.0
	});
	const Z = eye( N );
	const SR = new Float64Array([ 5.0, 5.0, 3.0, 3.0, 2.0 ]);
	const SI = new Float64Array([ 1.0, -1.0, 0.5, -0.5, 0.0 ]);
	run( true, true, 0, N, 0, 7, 5, SR, SI, H, 0, 7, Z );
	assertArrayClose( toArray( H ), tc.H, 1e-12, 'H' );
});

// ---- Additional coverage tests (no fixtures — verify structural properties) ---- // eslint-disable-line max-len

/**
* IsUpperHessenberg.
*
* @private
* @param {*} H - H
* @param {*} N - N
* @param {number} tol - tolerance
* @returns {*} result
*/
function isUpperHessenberg( H, N, tol ) {
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			if ( !( Math.abs( H[ i + j * N ] ) <= tol ) ) {
				return false;
			}
		}
	}
	return true;
}

/**
* Matmul.
*
* @private
* @param {*} A - A
* @param {*} B - B
* @param {*} N - N
* @returns {*} result
*/
function matmul( A, B, N ) {
	const C = new Float64Array( N * N );
	let i, j, k;
	for ( j = 0; j < N; j++ ) {
		for ( k = 0; k < N; k++ ) {
			for ( i = 0; i < N; i++ ) {
				C[ i + j * N ] += A[ i + k * N ] * B[ k + j * N ];
			}
		}
	}
	return C;
}

/**
* TransposeM.
*
* @private
* @param {*} A - A
* @param {*} N - N
* @returns {*} result
*/
function transposeM( A, N ) {
	const AT = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			AT[ i + j * N ] = A[ j + i * N ];
		}
	}
	return AT;
}

/**
* MatFrobNorm.
*
* @private
* @param {*} A - A
* @param {*} N - N
* @returns {*} result
*/
function matFrobNorm( A, N ) {
	let s = 0.0;
	let i;
	for ( i = 0; i < N * N; i++ ) {
		s += A[ i ] * A[ i ];
	}
	return Math.sqrt( s );
}

test( 'dlaqr5: bmp22 at KTOP-1 (ktop=0, kbot=1, 2 shifts)', function t() {

	const N = 4;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 4.0;
	H[ 0 + 1 * N ] = 3.0;
	H[ 1 + 0 * N ] = 1.0;
	H[ 1 + 1 * N ] = 3.0;
	H[ 2 + 2 * N ] = 2.0;
	H[ 3 + 3 * N ] = 1.0;
	const Z = eye( N );
	const SR = new Float64Array( [ 3.5, 3.5 ] );
	const SI = new Float64Array( [ 0.5, -0.5 ] );
	run( true, true, 0, N, 0, 1, 2, SR, SI, H, 0, 1, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-14 ), 'H should be upper Hessenberg' );
});

test( 'dlaqr5: tiny sub-diagonals trigger deflation (convergence test)', function t() { // eslint-disable-line max-len
	let i;

	const N = 6;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 5.0;
	H[ 0 + 1 * N ] = 2.0;
	H[ 0 + 2 * N ] = 1.0;
	H[ 0 + 3 * N ] = 0.5;
	H[ 0 + 4 * N ] = 0.3;
	H[ 0 + 5 * N ] = 0.2;
	H[ 1 + 0 * N ] = 1e-16;
	H[ 1 + 1 * N ] = 4.0;
	H[ 1 + 2 * N ] = 1.5;
	H[ 1 + 3 * N ] = 0.8;
	H[ 1 + 4 * N ] = 0.4;
	H[ 1 + 5 * N ] = 0.3;
	H[ 2 + 1 * N ] = 1e-16;
	H[ 2 + 2 * N ] = 3.0;
	H[ 2 + 3 * N ] = 1.0;
	H[ 2 + 4 * N ] = 0.5;
	H[ 2 + 5 * N ] = 0.2;
	H[ 3 + 2 * N ] = 1e-16;
	H[ 3 + 3 * N ] = 2.0;
	H[ 3 + 4 * N ] = 0.6;
	H[ 3 + 5 * N ] = 0.3;
	H[ 4 + 3 * N ] = 1e-16;
	H[ 4 + 4 * N ] = 1.5;
	H[ 4 + 5 * N ] = 0.5;
	H[ 5 + 4 * N ] = 1e-16;
	H[ 5 + 5 * N ] = 0.8;
	const Horig = new Float64Array( H );
	const Z = eye( N );
	const SR = new Float64Array( [ 3.0, 3.0 ] );
	const SI = new Float64Array( [ 0.5, -0.5 ] );
	run( true, true, 0, N, 0, 5, 2, SR, SI, H, 0, 5, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-12 ), 'H should be upper Hessenberg' );
	const ZtH = matmul( transposeM( Z, N ), Horig, N );
	const ZtHZ = matmul( ZtH, Z, N );
	const diff = new Float64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		diff[ i ] = ZtHZ[ i ] - H[ i ];
	}
	const relErr = matFrobNorm( diff, N ) / Math.max( matFrobNorm( Horig, N ), 1.0 );
	assert.ok( relErr < 1e-12, 'Similarity transform should be preserved (relErr=' + relErr + ')' ); // eslint-disable-line max-len
});

test( 'dlaqr5: zero-diagonal matrix (tst1 === 0 branch)', function t() {

	const N = 6;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 0.0;
	H[ 0 + 1 * N ] = 2.0;
	H[ 0 + 2 * N ] = 1.0;
	H[ 0 + 3 * N ] = 0.5;
	H[ 0 + 4 * N ] = 0.3;
	H[ 0 + 5 * N ] = 0.2;
	H[ 1 + 0 * N ] = 1e-17;
	H[ 1 + 1 * N ] = 0.0;
	H[ 1 + 2 * N ] = 1.5;
	H[ 1 + 3 * N ] = 0.8;
	H[ 1 + 4 * N ] = 0.4;
	H[ 1 + 5 * N ] = 0.3;
	H[ 2 + 1 * N ] = 1e-17;
	H[ 2 + 2 * N ] = 0.0;
	H[ 2 + 3 * N ] = 1.0;
	H[ 2 + 4 * N ] = 0.5;
	H[ 2 + 5 * N ] = 0.2;
	H[ 3 + 2 * N ] = 1e-17;
	H[ 3 + 3 * N ] = 0.0;
	H[ 3 + 4 * N ] = 0.6;
	H[ 3 + 5 * N ] = 0.3;
	H[ 4 + 3 * N ] = 1e-17;
	H[ 4 + 4 * N ] = 0.0;
	H[ 4 + 5 * N ] = 0.5;
	H[ 5 + 4 * N ] = 1e-17;
	H[ 5 + 5 * N ] = 0.0;
	const Z = eye( N );
	const SR = new Float64Array( [ 1.0, 1.0 ] );
	const SI = new Float64Array( [ 0.5, -0.5 ] );
	run( true, true, 0, N, 0, 5, 2, SR, SI, H, 0, 5, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-10 ), 'H should be upper Hessenberg' );
});

test( 'dlaqr5: accum with wantt=false (kacc22=2)', function t() {

	const N = 8;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 10;
	H[ 0 + 1 * N ] = 2;
	H[ 0 + 2 * N ] = 1;
	H[ 0 + 3 * N ] = 0.5;
	H[ 0 + 4 * N ] = 0.3;
	H[ 0 + 5 * N ] = 0.2;
	H[ 0 + 6 * N ] = 0.1;
	H[ 0 + 7 * N ] = 0.05;
	H[ 1 + 0 * N ] = 3;
	H[ 1 + 1 * N ] = 9;
	H[ 1 + 2 * N ] = 2;
	H[ 1 + 3 * N ] = 1;
	H[ 1 + 4 * N ] = 0.4;
	H[ 1 + 5 * N ] = 0.3;
	H[ 1 + 6 * N ] = 0.2;
	H[ 1 + 7 * N ] = 0.1;
	H[ 2 + 1 * N ] = 2.5;
	H[ 2 + 2 * N ] = 8;
	H[ 2 + 3 * N ] = 1.5;
	H[ 2 + 4 * N ] = 0.5;
	H[ 2 + 5 * N ] = 0.4;
	H[ 2 + 6 * N ] = 0.3;
	H[ 2 + 7 * N ] = 0.15;
	H[ 3 + 2 * N ] = 2;
	H[ 3 + 3 * N ] = 7;
	H[ 3 + 4 * N ] = 1;
	H[ 3 + 5 * N ] = 0.5;
	H[ 3 + 6 * N ] = 0.4;
	H[ 3 + 7 * N ] = 0.2;
	H[ 4 + 3 * N ] = 1.5;
	H[ 4 + 4 * N ] = 6;
	H[ 4 + 5 * N ] = 1;
	H[ 4 + 6 * N ] = 0.5;
	H[ 4 + 7 * N ] = 0.3;
	H[ 5 + 4 * N ] = 1;
	H[ 5 + 5 * N ] = 5;
	H[ 5 + 6 * N ] = 0.8;
	H[ 5 + 7 * N ] = 0.4;
	H[ 6 + 5 * N ] = 0.8;
	H[ 6 + 6 * N ] = 4;
	H[ 6 + 7 * N ] = 0.6;
	H[ 7 + 6 * N ] = 0.5;
	H[ 7 + 7 * N ] = 3;
	const Z = eye( N );
	const SR = new Float64Array( [ 5, 5, 3, 3 ] );
	const SI = new Float64Array( [ 1, -1, 0.5, -0.5 ] );
	run( false, true, 2, N, 0, 7, 4, SR, SI, H, 0, 7, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-10 ), 'H should be upper Hessenberg' );
});

test( 'dlaqr5: bmp22 with larger window (ktop=0, kbot=3, 4 shifts)', function t() { // eslint-disable-line max-len

	const N = 6;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 6.0;
	H[ 0 + 1 * N ] = 2.0;
	H[ 0 + 2 * N ] = 1.5;
	H[ 0 + 3 * N ] = 1.0;
	H[ 0 + 4 * N ] = 0.5;
	H[ 0 + 5 * N ] = 0.3;
	H[ 1 + 0 * N ] = 2.0;
	H[ 1 + 1 * N ] = 5.0;
	H[ 1 + 2 * N ] = 2.0;
	H[ 1 + 3 * N ] = 1.5;
	H[ 1 + 4 * N ] = 0.8;
	H[ 1 + 5 * N ] = 0.4;
	H[ 2 + 1 * N ] = 1.8;
	H[ 2 + 2 * N ] = 4.0;
	H[ 2 + 3 * N ] = 1.0;
	H[ 2 + 4 * N ] = 0.6;
	H[ 2 + 5 * N ] = 0.35;
	H[ 3 + 2 * N ] = 1.2;
	H[ 3 + 3 * N ] = 3.0;
	H[ 3 + 4 * N ] = 0.9;
	H[ 3 + 5 * N ] = 0.5;
	H[ 4 + 3 * N ] = 0.7;
	H[ 4 + 4 * N ] = 2.0;
	H[ 4 + 5 * N ] = 0.6;
	H[ 5 + 4 * N ] = 0.4;
	H[ 5 + 5 * N ] = 1.0;
	const Z = eye( N );
	const SR = new Float64Array( [ 4.0, 4.0, 2.0, 1.0 ] );
	const SI = new Float64Array( [ 1.0, -1.0, 0.0, 0.0 ] );
	run( true, true, 0, N, 0, 3, 4, SR, SI, H, 0, 5, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-10 ), 'H should be upper Hessenberg' );
});

test( 'dlaqr5: 3x3 with 2 shifts (minimal for 3x3 bulge + deflation)', function t() { // eslint-disable-line max-len
	let i;

	const N = 3;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 3.0;
	H[ 0 + 1 * N ] = 2.0;
	H[ 0 + 2 * N ] = 1.0;
	H[ 1 + 0 * N ] = 1.0;
	H[ 1 + 1 * N ] = 2.0;
	H[ 1 + 2 * N ] = 1.5;
	H[ 2 + 1 * N ] = 0.5;
	H[ 2 + 2 * N ] = 1.0;
	const Horig = new Float64Array( H );
	const Z = eye( N );
	const SR = new Float64Array( [ 2.5, 2.5 ] );
	const SI = new Float64Array( [ 0.3, -0.3 ] );
	run( true, true, 0, N, 0, 2, 2, SR, SI, H, 0, 2, Z );
	const ZtH = matmul( transposeM( Z, N ), Horig, N );
	const ZtHZ = matmul( ZtH, Z, N );
	const diff = new Float64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		diff[ i ] = ZtHZ[ i ] - H[ i ];
	}
	const relErr = matFrobNorm( diff, N ) / Math.max( matFrobNorm( Horig, N ), 1.0 );
	assert.ok( relErr < 1e-12, 'Similarity transform preserved (relErr=' + relErr + ')' ); // eslint-disable-line max-len
});

test( 'dlaqr5: zero-diagonal with large sub-diags (tst1 === 0, 3x3 path)', function t() { // eslint-disable-line max-len

	const N = 6;
	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 0.0;
	H[ 0 + 1 * N ] = 2.0;
	H[ 0 + 2 * N ] = 1.0;
	H[ 0 + 3 * N ] = 0.5;
	H[ 0 + 4 * N ] = 0.3;
	H[ 0 + 5 * N ] = 0.2;
	H[ 1 + 0 * N ] = 1.5;
	H[ 1 + 1 * N ] = 0.0;
	H[ 1 + 2 * N ] = 1.5;
	H[ 1 + 3 * N ] = 0.8;
	H[ 1 + 4 * N ] = 0.4;
	H[ 1 + 5 * N ] = 0.3;
	H[ 2 + 1 * N ] = 1.2;
	H[ 2 + 2 * N ] = 0.0;
	H[ 2 + 3 * N ] = 1.0;
	H[ 2 + 4 * N ] = 0.5;
	H[ 2 + 5 * N ] = 0.2;
	H[ 3 + 2 * N ] = 1.0;
	H[ 3 + 3 * N ] = 0.0;
	H[ 3 + 4 * N ] = 0.6;
	H[ 3 + 5 * N ] = 0.3;
	H[ 4 + 3 * N ] = 0.8;
	H[ 4 + 4 * N ] = 0.0;
	H[ 4 + 5 * N ] = 0.5;
	H[ 5 + 4 * N ] = 0.6;
	H[ 5 + 5 * N ] = 0.0;
	const Z = eye( N );
	const SR = new Float64Array( [ 1.0, 1.0 ] );
	const SI = new Float64Array( [ 0.5, -0.5 ] );
	run( true, true, 0, N, 0, 5, 2, SR, SI, H, 0, 5, Z );
	assert.ok( isUpperHessenberg( H, N, 1e-10 ), 'H should be upper Hessenberg' );
});

/**
* Asserts that Z is orthogonal, Z^T * H0 * Z = H within 1e-12 * N * ||H0||, and H is upper Hessenberg.
*
* @private
* @param {Float64Array} H0 - matrix before the sweep
* @param {Float64Array} H - matrix after the sweep
* @param {Float64Array} Z - accumulated orthogonal transformation (Z = I on entry)
* @param {PositiveInteger} N - order
* @param {string} msg - message prefix
*/
function assertSweepSimilar( H0, H, Z, N, msg ) {
	const tol = 1e-12 * N;
	const ZtZ = matmul( transposeM( Z, N ), Z, N );
	const ZtHZ = matmul( matmul( transposeM( Z, N ), H0, N ), Z, N );
	let i;
	for ( i = 0; i < N; i++ ) {
		ZtZ[ i + ( i * N ) ] -= 1.0;
	}
	for ( i = 0; i < N * N; i++ ) {
		ZtHZ[ i ] -= H[ i ];
	}
	assert.ok( matFrobNorm( ZtZ, N ) <= tol, msg + ': Z orthogonal' );
	assert.ok( matFrobNorm( ZtHZ, N ) <= tol * Math.max( matFrobNorm( H0, N ), 1.0 ), msg + ': Z^T*H0*Z = H' );
	assert.ok( isUpperHessenberg( H, N, 0.0 ), msg + ': H upper Hessenberg' );
}

test( 'dlaqr5: zero shifts on a cyclic permutation keep the zero diagonal (tst1 === 0 in both convergence tests) without false deflation', function t() {
	// The bulges are exact permutations here, so H keeps a zero diagonal and the convergence test falls back to the neighbouring entries; every subdiagonal is a unit entry and must survive.
	const N = 8;
	let kacc22;
	let ns;
	let H0;
	let H;
	let Z;
	let i;
	for ( ns = 2; ns <= 4; ns += 2 ) {
		for ( kacc22 = 0; kacc22 <= 2; kacc22++ ) {
			H0 = new Float64Array( N * N );
			for ( i = 1; i < N; i++ ) {
				H0[ i + ( ( i - 1 ) * N ) ] = 1.0;
			}
			H0[ ( N - 1 ) * N ] = 1.0;
			H = new Float64Array( H0 );
			Z = eye( N );
			run( true, true, kacc22, N, 0, N - 1, ns, new Float64Array( ns ), new Float64Array( ns ), H, 0, N - 1, Z );
			assertSweepSimilar( H0, H, Z, N, 'ns=' + ns + ' kacc22=' + kacc22 );
			for ( i = 1; i < N; i++ ) {
				assert.strictEqual( Math.abs( H[ i + ( ( i - 1 ) * N ) ] ), 1.0, 'ns=' + ns + ' kacc22=' + kacc22 + ': |H(' + ( i + 1 ) + ',' + i + ')| = 1' );
			}
		}
	}
});

test( 'dlaqr5: bulge collapsing on a zero subdiagonal is replaced by a fresh bulge (negligible fill)', function t() {
	// H(3,2) = 0 and a shift pair with real part (H(1,1)+H(2,2))/2 make the first reflector act on rows 1:2 only, so the bulge below it collapses (H(4,1) = H(4,2) = 0, H(4,3) != 0) and is reintroduced from the shifts.
	const N = 8;
	const H0 = new Float64Array( N * N );
	let s = 7;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			s = ( s * 16807 ) % 2147483647;
			H0[ i + ( j * N ) ] = ( s / 2147483647 ) - 0.5;
		}
	}
	H0[ 2 + N ] = 0.0;
	const a = ( H0[ 0 ] + H0[ 1 + N ] ) / 2.0;
	const H = new Float64Array( H0 );
	const Z = eye( N );
	run( true, true, 0, N, 0, N - 1, 2, new Float64Array( [ a, a ] ), new Float64Array( [ 0.3, -0.3 ] ), H, 0, N - 1, Z );
	assertSweepSimilar( H0, H, Z, N, 'collapsed bulge' );
});

test( 'dlaqr5: bulge collapsing by destructive underflow keeps the old reflector when a fresh one would cause fill', function t() {
	// H(4,3) is the smallest subnormal, so the delayed update H(4,1) = -V(3)*H(4,3)*tau underflows to zero: the bulge looks collapsed while H(2,1), H(3,1) are O(1), and the reintroduced bulge would create non-negligible fill.
	const N = 6;
	const H0 = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			H0[ i + ( j * N ) ] = 1.0 + ( ( ( 3 * i ) + ( 7 * j ) ) % 5 ) / 4.0;
		}
	}
	H0[ 3 + ( 2 * N ) ] = 5e-324;
	const H = new Float64Array( H0 );
	const Z = eye( N );
	run( true, true, 0, N, 0, N - 1, 2, new Float64Array( [ 0.5, 0.5 ] ), new Float64Array( [ 0.25, -0.25 ] ), H, 0, N - 1, Z );
	assertSweepSimilar( H0, H, Z, N, 'underflow collapse' );
});

test( 'dlaqr5: subdiagonal between SMLNUM for ULP = DLAMCH(P) and DLAMCH(E) is not deflated (ticket 0089)', function t() {
	// Reference: ULP = DLAMCH('Precision') = 2^-52 and SMLNUM = SAFMIN*(N/ULP) = 2^-968 for N = 4. The whole problem (H and the shifts) is scaled by s = 2^-965, so ULP*TST1 < SMLNUM and the deflation test is decided by SMLNUM. After the sweep, H(2,1) = 0.1807*s ~ 1.45*2^-968 lies in (2^-968, 2^-967]: the reference keeps it, while SMLNUM = 2^-967 (ULP = 2^-53) would set it to zero. Expected values (H/s, column-major) are the output of the reference Fortran DLAQR5 for these inputs.
	let i;
	const N = 4;
	const s = Math.pow( 2.0, -965 );
	const H0 = [ 4.0, 1.0, 0.0, 0.0, 3.0, 2.0, 0.5, 0.0, 1.0, 1.0, 3.0, 0.25, 2.0, 0.5, 1.0, 1.0 ];
	const H = new Float64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		H[ i ] = H0[ i ] * s;
	}
	const SR = new Float64Array( [ 1.5 * s, 2.5 * s ] );
	const SI = new Float64Array( 2 );
	const Z = eye( N );
	dlaqr5( false, false, 0, N, 0, 3, 2, SR, 1, 0, SI, 1, 0, H, 1, N, 0, 0, 3, Z, 1, N, 0, new Float64Array( 6 ), 1, 3, 0, new Float64Array( 16 ), 1, 4, 0, N, new Float64Array( 16 ), 1, 4, 0, N, new Float64Array( 16 ), 1, 4, 0 );
	const out = new Float64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		out[ i ] = H[ i ] / s;
	}
	assert.notStrictEqual( H[ 1 ], 0.0, 'H(2,1) must not be deflated' );
	assertArrayClose( toArray( out ), [
		5.01631116687578249, 1.80748321908646120e-1, 0.0, 0.0,
		2.35177281460280740, 1.05559669853640026, 3.97167869435735454e-1, 0.0,
		1.07945940981446253, 6.74713037402761451e-1, 2.89967874513298041, -2.17996451684227904e-1,
		-1.92357811967420189, 8.77203744740730207e-2, -8.49693426377013505e-1, 1.02841338945483529
	], 1e-13, 'H' );
});

test( 'dlaqr5: vigilant deflation (Ahues & Tisseur) decisions at the bottom 2-by-2 reflection and in the 3-by-3 chain', function t() {
	// H(2,1) = 0 makes every reflector trivial, so the sweep leaves H unchanged except for the deflation decision on H(3,2): at the bottom 2-by-2 reflection for N = 4, in the chain of 3-by-3 reflections for N = 5. Case 1 has |H(3,2)| = ULP*TST1 exactly and case 2 has H21*(H12/SCL) = ULP*TST2 exactly (both deflate); cases 3 and 4 do not deflate. Expected values are the reference Fortran DLAQR5's output.
	const params = [ [ 1.0, 0.5, 2.0, 3.0 ], [ 0.0, 0.5, 0.5, 0.5 ], [ 0.0, 1.0, 0.5, 0.5 ], [ 1.0, 2.0, 0.5, 0.25 ] ];
	const fixtures = [ [ vigilant_bmp22_1, vigilant_bmp22_2, vigilant_bmp22_3, vigilant_bmp22_4 ], [ vigilant_chain_1, vigilant_chain_2, vigilant_chain_3, vigilant_chain_4 ] ]; // eslint-disable-line max-len
	let tc;
	let p;
	let H;
	let Z;
	let N;
	let i;
	let n;
	for ( n = 0; n < 2; n++ ) {
		N = 4 + n;
		for ( i = 0; i < params.length; i++ ) {
			tc = fixtures[ n ][ i ];
			p = params[ i ];
			H = vigilantMatrix( N, p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
			Z = eye( N );
			run( true, true, 0, N, 0, N - 1, 2, new Float64Array( [ 1.5, 1.5 ] ), new Float64Array( [ 0.5, -0.5 ] ), H, 0, N - 1, Z );
			assertArrayClose( toArray( H ), tc.H, 0.0, tc.name + ': H' );
			assertArrayClose( toArray( Z ), tc.Z, 0.0, tc.name + ': Z' );
		}
	}
});

test( 'dlaqr5: initial reflectors built from distinct shifts (2-by-2 bottom reflector at KTOP-1, reintroduced collapsed bulge)', function t() {
	// tt_*: KBOT = KTOP+1, so the only reflector is the 2-by-2 one at the bottom generated from the shift pair (K = KTOP-1). collapse_*: H(2,1) = 0 makes the first bulge trivial; it collapses one step later (H(4,1) = H(4,2) = 0, H(4,3) != 0) and is reintroduced from the shifts with zero fill. Distinct real shifts (and a complex pair) make the result depend on each shift of the pair. Expected values are the reference Fortran DLAQR5's output.
	const cases = [
		[ tt_real_ns2, true, true, 0, 4, 2, 3, [ 1.25, -0.75 ], [ 0.0, 0.0 ] ],
		[ tt_cplx_ns2, true, true, 0, 4, 2, 3, [ 1.25, 1.25 ], [ 0.5, -0.5 ] ],
		[ tt_real_ns4_kacc22_2, true, true, 2, 4, 2, 3, [ 2.0, -1.0, 1.25, -0.75 ], [ 0.0, 0.0, 0.0, 0.0 ] ],
		[ tt_real_ns4_kacc22_1_nott, false, false, 1, 4, 2, 3, [ 2.0, -1.0, 1.25, -0.75 ], [ 0.0, 0.0, 0.0, 0.0 ] ],
		[ tt_real_ns2_ktop1, true, true, 0, 3, 1, 2, [ 1.25, -0.75 ], [ 0.0, 0.0 ] ],
		[ collapse_real_ns2, true, true, 0, 6, 1, 6, [ 1.25, -0.5 ], [ 0.0, 0.0 ] ],
		[ collapse_cplx_ns2, true, true, 0, 6, 1, 6, [ 1.0, 1.0 ], [ 0.5, -0.5 ] ],
		[ collapse_real_ns4_kacc22_1, true, true, 1, 6, 1, 6, [ 2.0, -1.0, 1.25, -0.5 ], [ 0.0, 0.0, 0.0, 0.0 ] ],
		[ collapse_real_ns4_kacc22_2, true, true, 2, 6, 1, 6, [ 2.0, -1.0, 1.25, -0.5 ], [ 0.0, 0.0, 0.0, 0.0 ] ]
	];
	let ktop;
	let kbot;
	let tc;
	let c;
	let H;
	let Z;
	let N;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		c = cases[ i ];
		tc = c[ 0 ];
		N = c[ 4 ];
		ktop = c[ 5 ];
		kbot = c[ 6 ];
		H = shiftMatrix( N );
		if ( ktop > 1 ) {
			H[ ( ktop - 1 ) + ( ( ktop - 2 ) * N ) ] = 0.0;
		}
		if ( tc.name.indexOf( 'collapse' ) === 0 ) {
			H[ 1 ] = 0.0;
		}
		Z = eye( N );
		run( c[ 1 ], c[ 2 ], c[ 3 ], N, ktop - 1, kbot - 1, c[ 7 ].length, new Float64Array( c[ 7 ] ), new Float64Array( c[ 8 ] ), H, 0, N - 1, Z );
		assertArrayClose( toArray( H ), tc.H, 1e-14, tc.name + ': H' );
		assertArrayClose( toArray( Z ), tc.Z, 1e-14, tc.name + ': Z' );
	}
});

test( 'dlaqr5: zero-diagonal matrices (TST1 = 0, so each augmenting neighbour decides a deflation), trash below the subdiagonal, partial ILOZ:IHIZ, small NH and NV', function t() {
	// Weighted permutation-like Hessenberg matrices (entries 0, +-1, 2 and tiny ones), mostly with zero shifts: the reflectors are exact, the diagonal stays zero, and the deflation of a tiny subdiagonal depends on which of H(K,K-1), H(K,K-2), H(K+2,K+1), H(K+3,K+1), H(K+4,K+1) augment TST1, both in the 3-by-3 chain and at the 2-by-2 reflection at the bottom. NSHFTS = 4..8 chains several bulges; KACC22 = 0, 1, 2 with WANTT true and false. Expected values (signed zeros included) are the reference Fortran DLAQR5's output.
	const cases = [ zerodiag_1, zerodiag_2, zerodiag_3, zerodiag_4, zerodiag_5, zerodiag_6 ];
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		checkFixtureCase( cases[ i ] );
	}
});

test( 'dlaqr5: collapsed bulge kept with trepidation (destructive underflow) or replaced when its fill lies between ULP*(|H11|+|H12|+|H33|) and ULP*(|H11|+|H22|+|H33|)', function t() {
	// H(4,3) is the smallest subnormal, so the delayed update H(4,1) = -V(3)*H(4,3)*TAU underflows and the bulge collapses at K = 1. collapse_underflow: the reintroduced bulge would cause non-negligible fill, so the old reflector is kept and H(4,1) is set to +0 (not left as -0). collapse_window: H(2,1) = 2^-19 and H(2,2) = 64 make the fill about 16 ULP, below ULP*(|H(1,1)|+|H(2,2)|+|H(3,3)|) ~ 66 ULP but above the sums with H(1,2) or H(2,1) in place of H(2,2), so the bulge is replaced. Expected values are the reference Fortran DLAQR5's output.
	checkFixtureCase( collapse_underflow );
	checkFixtureCase( collapse_window );
});
