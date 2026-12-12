/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { importWithConstants, importWithDependencies } from '../../../../test/harness/constants.js';
import dlasq3 from './../../dlasq3/lib/base.js';
import dlasq2 from './../lib/strided.js';

// FIXTURES //

import n0 from './fixtures/n0.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import n2 from './fixtures/n2.json' with { type: 'json' };
import n2_swap from './fixtures/n2_swap.json' with { type: 'json' };
import n3_basic from './fixtures/n3_basic.json' with { type: 'json' };
import n4_basic from './fixtures/n4_basic.json' with { type: 'json' };
import n3_diagonal from './fixtures/n3_diagonal.json' with { type: 'json' };
import n5_basic from './fixtures/n5_basic.json' with { type: 'json' };
import n3_reversal from './fixtures/n3_reversal.json' with { type: 'json' };
import n4_identity_like from './fixtures/n4_identity_like.json' with { type: 'json' };
import n2_zero_offdiag from './fixtures/n2_zero_offdiag.json' with { type: 'json' };
import n1_zero_q from './fixtures/n1_zero_q.json' with { type: 'json' };
import n2_signed_zeros from './fixtures/n2_signed_zeros.json' with { type: 'json' };
import n3_reversal_tie from './fixtures/n3_reversal_tie.json' with { type: 'json' };
import n4_safmin_tie from './fixtures/n4_safmin_tie.json' with { type: 'json' };
import n3_safmin_tie from './fixtures/n3_safmin_tie.json' with { type: 'json' };
import n5_tol2_splits from './fixtures/n5_tol2_splits.json' with { type: 'json' };
import n8_initial_splits from './fixtures/n8_initial_splits.json' with { type: 'json' };
import n9_tol2_interior from './fixtures/n9_tol2_interior.json' with { type: 'json' };
import n6_graded_a from './fixtures/n6_graded_a.json' with { type: 'json' };
import n7_graded_b from './fixtures/n7_graded_b.json' with { type: 'json' };
import n8_graded_c from './fixtures/n8_graded_c.json' with { type: 'json' };
import n9_graded_d from './fixtures/n9_graded_d.json' with { type: 'json' };
import n10_graded_e from './fixtures/n10_graded_e.json' with { type: 'json' };
import n10_extreme_a from './fixtures/n10_extreme_a.json' with { type: 'json' };
import n10_extreme_b from './fixtures/n10_extreme_b.json' with { type: 'json' };
import n10_extreme_c from './fixtures/n10_extreme_c.json' with { type: 'json' };
import n10_subnormal_scale from './fixtures/n10_subnormal_scale.json' with { type: 'json' };
import n8_inf_entries from './fixtures/n8_inf_entries.json' with { type: 'json' };
import n7_iteration_limit_two_blocks from './fixtures/n7_iteration_limit_two_blocks.json' with { type: 'json' };
import n5_iteration_limit_restore_two_passes from './fixtures/n5_iteration_limit_restore_two_passes.json' with { type: 'json' };
import n7_iteration_limit_restore_two_passes from './fixtures/n7_iteration_limit_restore_two_passes.json' with { type: 'json' };
import n6_iteration_limit_restore_zero_shift from './fixtures/n6_iteration_limit_restore_zero_shift.json' with { type: 'json' };
import n5_flip_tie from './fixtures/n5_flip_tie.json' with { type: 'json' };
import n10_tau_zeroed from './fixtures/n10_tau_zeroed.json' with { type: 'json' };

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
	if ( expected === 0.0 ) {
		assert.ok( Math.abs( actual ) <= tol, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
		return;
	}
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
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Creates a Float64Array of given size, optionally initialized from an object.
* mapping 1-based indices to values.
*/
function createZ( size, vals ) {
	const z = new Float64Array( size );
	let k;
	if ( vals ) {
		for ( k = 0; k < vals.length; k++ ) {
			z[ k ] = vals[ k ];
		}
	}
	return z;
}

/**
* Computes the eigenvalues (in decreasing order) of the symmetric tridiagonal matrix `B^T B` associated with a qd array, where `B` is upper bidiagonal with diagonal `sqrt(q)` and superdiagonal `sqrt(e)`, using cyclic Jacobi rotations on the dense matrix (an oracle independent of dqds).
*
* @private
* @param {Array} qe - qd values `[q1, e1, q2, e2, ..., qN]`
* @returns {Array} eigenvalues sorted in decreasing order
*/
function jacobiEigs( qe ) {
	const N = ( qe.length + 1 ) / 2;
	const A = [];
	let akp;
	let akr;
	let sw;
	let th;
	let c;
	let s;
	let t;
	let i;
	let p;
	let r;
	let k;
	for ( i = 0; i < N; i++ ) {
		A.push( new Array( N ).fill( 0.0 ) );
	}
	// (B^T B) is tridiagonal: diag q(i) + e(i-1), offdiag sqrt(q(i)*e(i))
	for ( i = 0; i < N; i++ ) {
		A[ i ][ i ] = qe[ 2 * i ] + ( ( i > 0 ) ? qe[ ( 2 * i ) - 1 ] : 0.0 );
		if ( i < N - 1 ) {
			A[ i ][ i + 1 ] = Math.sqrt( qe[ 2 * i ] * qe[ ( 2 * i ) + 1 ] );
			A[ i + 1 ][ i ] = A[ i ][ i + 1 ];
		}
	}
	for ( sw = 0; sw < 60; sw++ ) {
		for ( p = 0; p < N; p++ ) {
			for ( r = p + 1; r < N; r++ ) {
				if ( Math.abs( A[ p ][ r ] ) < 1e-300 ) {
					continue;
				}
				th = ( A[ r ][ r ] - A[ p ][ p ] ) / ( 2.0 * A[ p ][ r ] );
				t = ( ( th < 0.0 ) ? -1.0 : 1.0 ) / ( Math.abs( th ) + Math.sqrt( ( th * th ) + 1.0 ) ); // eslint-disable-line max-len
				c = 1.0 / Math.sqrt( ( t * t ) + 1.0 );
				s = t * c;
				for ( k = 0; k < N; k++ ) {
					akp = A[ k ][ p ];
					akr = A[ k ][ r ];
					A[ k ][ p ] = ( c * akp ) - ( s * akr );
					A[ k ][ r ] = ( s * akp ) + ( c * akr );
				}
				for ( k = 0; k < N; k++ ) {
					akp = A[ p ][ k ];
					akr = A[ r ][ k ];
					A[ p ][ k ] = ( c * akp ) - ( s * akr );
					A[ r ][ k ] = ( s * akp ) + ( c * akr );
				}
			}
		}
	}
	return A.map( ( row, j ) => row[ j ] ).sort( ( x, y ) => y - x );
}

/**
* Asserts that `z[ 0 : 4N ]` equals a reference fixture bit for bit: every value, the sign of every zero, and each non-finite entry (fixtures carry Inf and NaN as `zclass` 1/2/3 next to a 0 in `z`).
*
* @private
* @param {Float64Array} z - output array
* @param {Object} tc - fixture
* @param {string} msg - assertion message
*/
function assertFixtureBits( z, tc, msg ) {
	const NONFINITE = [ null, Infinity, -Infinity, NaN ];
	let expected;
	let i;
	for ( i = 0; i < tc.z.length; i++ ) {
		expected = ( tc.zclass[ i ] === 0 ) ? tc.z[ i ] : NONFINITE[ tc.zclass[ i ] ];
		assert.ok( Object.is( z[ i ], expected ), msg + '[' + i + ']: expected ' + expected + ', got ' + z[ i ] );
	}
}

// Inputs that reach the special branches, each compared bit for bit with the reference (test/fortran/test_dlasq2.f90): ties at the comparison boundaries (a zero q in the negativity checks, CBIAS*q(1) equal to q(N), SAFMIN*q equal to the dqd denominator), signed zeros, e's at or near TOL2 times their q that split in the initial dqd pass, graded matrices that split mid-iteration, subnormal, huge and Inf entries. `nbigFactor` runs the module with its dqds iteration limit NBIG_FACTOR*( N0-I0+1 ) lowered, as the Fortran case does with DLASQ2X (the reference with the same limit), to reach the INFO = 2 exit.
const SPECIAL = [
	{ 'tc': n1_zero_q, 'N': 1, 'qe': [ 0.0 ] },
	{ 'tc': n2_signed_zeros, 'N': 2, 'qe': [ 0.0, 0.0, -0.0 ] },
	{ 'tc': n3_reversal_tie, 'N': 3, 'qe': [ 2.0, 1e-30, 4.0, 4.0, 3.0 ] },
	{ 'tc': n4_safmin_tie, 'N': 4, 'qe': [ 1000.0, 1e-300, 1.3350443151043208e-307, 6.452714189670884e-307, 35.0, 1e+300, 1.0 ] },
	{ 'tc': n3_safmin_tie, 'N': 3, 'qe': [ 7.0, 18.0, 5.5626846462680035e-307, 1.0, 1.0 ] },
	{ 'tc': n5_tol2_splits, 'N': 5, 'qe': [ 2.0, 1e-8, 1.0, 9.860761315262648e-28, 1.5, 1e-8, 8.0, 4.0, 2.5 ] },
	{ 'tc': n8_initial_splits, 'N': 8, 'qe': [ 10.0, 1e-8, 3.0, 1.4791141972893971e-27, 6.0, 1.0, 100.0, 1e-200, 6.0, 1.4791141972893971e-27, 7.0, 0.0, 10.0, 1e-300, 0.0 ] },
	{ 'tc': n9_tol2_interior, 'N': 9, 'qe': [ 2.0, 1.0, 1.0, 2.0, 0.0, 1.9721522630525295e-27, 1.0, 9.860761315262648e-28, 0.5, 3.0, 1.0, 3.0, 2.0, 4.930380657631324e-28, 0.0, 3.0, 2.0 ] },
	{ 'tc': n6_graded_a, 'N': 6, 'qe': [ 1.25, 80.0, 1.1920928955078125e-7, 4.76837158203125e-7, 1024.0, 0.00048828125, 0.0001220703125, 6.0, 0.00146484375, 1.0, 134217728.0 ] },
	{ 'tc': n7_graded_b, 'N': 7, 'qe': [ 32768.0, 128.0, 5.960464477539062e-7, 0.000732421875, 768.0, 0.00002288818359375, 2.60770320892334e-8, 1073741824.0, 9663676416.0, 0.0000016689300537109375, 1.6298145055770874e-9, 0.017578125, 34359738368.0 ] },
	{ 'tc': n8_graded_c, 'N': 8, 'qe': [ 128.0, 20971520.0, 1.4901161193847656e-8, 0.375, 41943040.0, 56.0, 8.940696716308594e-8, 402653184.0, 0.000001430511474609375, 0.0006103515625, 0.015625, 962072674304.0, 9663676416.0, 262144.0, 0.00000286102294921875 ] },
	{ 'tc': n9_graded_d, 'N': 9, 'qe': [ 6144.0, 98304.0, 3.0, 0.0000057220458984375, 51539607552.0, 6291456.0, 0.01171875, 0.015625, 0.125, 0.000732421875, 412316860416.0, 112.0, 20480.0, 171798691840.0, 4.0, 2097152.0, 0.0000016689300537109375 ] },
	{ 'tc': n10_graded_e, 'N': 10, 'qe': [ 8.940696716308594e-8, 100663296.0, 0.0234375, 0.0009765625, 32768.0, 4.6566128730773926e-9, 0.140625, 7516192768.0, 37748736.0, 262144.0, 131072.0, 0.03125, 0.078125, 17179869184.0, 3.725290298461914e-9, 0.0003662109375, 0.001953125, 50331648.0, 0.0078125 ] },
	{ 'tc': n10_extreme_a, 'N': 10, 'qe': [ 1e-100, 1.0, 1.0, 1e-100, 5e-324, 0.0, 5e-324, 1.0, 1e-320, 1e+300, 1e+300, 6.675221575521604e-308, 1e-320, 1e-300, 6.675221575521604e-308, 3.0, 10000000000.0, 10000000000.0, 5e-324 ] },
	{ 'tc': n10_extreme_b, 'N': 10, 'qe': [ 1e-300, 1.0, 0.0, 1e-300, 3.0, 1e-300, 1.0, 1e+300, 1e-320, 1e-100, 1e-320, 1e-320, 6.675221575521604e-308, 5e-324, 6.675221575521604e-308, 1.0, 1e-300, 1e+300, 5e-324 ] },
	{ 'tc': n10_extreme_c, 'N': 10, 'qe': [ 1e-200, 1e+200, 1e-100, 1.0, 1e-200, 1e-300, 5e-324, 6.675221575521604e-308, 3.0, 1e-320, 3.0, 1e-320, 3.0, 2.2250738585072014e-308, 1e-320, 5e-324, 5e-324, 1e+300, 3.0 ] },
	{ 'tc': n10_subnormal_scale, 'N': 10, 'qe': [ 3.3156184e-316, 2.0722615e-317, 2.0722615e-317, 1.036131e-317, 8.28904606e-316, 8.289046e-317, 3.88549e-318, 1.2433569e-316, 4.53307e-318, 1.036131e-317, 1.036131e-317, 3.88549e-318, 1.65780921e-315, 2.4867138e-316, 6.63123685e-316, 8.289046e-317, 2.98405658e-315, 1.036131e-317, 1.6578092e-316 ] },
	{ 'tc': n8_inf_entries, 'N': 8, 'qe': [ -0.0, 0.0, 1.0, 0.0, -0.0, Infinity, 1.0, Infinity, 0.0, 2.0, 0.0, 0.0, Infinity, 1.0, -0.0 ] },
	{ 'tc': n7_iteration_limit_two_blocks, 'N': 7, 'qe': [ 0.25, 0.5, 2.0, 0.25, 4.0, 2.0, 4.0, 1e-300, 3.0, 1e-300, 1.0, 2.0, 4.0 ], 'nbigFactor': 1 },

	// INFO = 2 under a block split off with SIGMA = 0 (marker Z(4*N1-1) = -0, Z(4*N1) nonzero): the reference takes a second restore pass over I0..N0 with SIGMA = -Z(4*N1-1) (ticket 0059)
	{ 'tc': n5_iteration_limit_restore_two_passes, 'N': 5, 'qe': [ 512.0, 0.015625, 0.03125, 2.384185791015625e-7, 4.0, 4194304.0, 0.03125, 2.0, 524288.0 ], 'nbigFactor': 1 },
	{ 'tc': n7_iteration_limit_restore_two_passes, 'N': 7, 'qe': [ 4096.0, 4096.0, 3.725290298461914e-9, 1.1920928955078125e-7, 1.0, 0.0000019073486328125, 0.0001220703125, 8.0, 8388608.0, 9.313225746154785e-10, 1024.0, 2097152.0, 0.03125 ], 'nbigFactor': 1 },

	// The same with I0 = 2: the second pass, with SIGMA = +0, still changes Z by rounding, so its scan must pass the -0 marker and reach I1 = 1
	{ 'tc': n6_iteration_limit_restore_zero_shift, 'N': 6, 'qe': [ 3.3e6, 5.8e-5, 1.9e-16, 1.3e-26, 4.0e-6, 1.5e4, 3.5e-3, 2.2, 2.4e11, 1.1e-14, 7.3e-11 ], 'nbigFactor': 1 },

	// The flip test's tie: after the two initial dqd passes, DEEMIN (at KMIN = 2) equals HALF*q(N0) exactly, so the qd array is flipped; q(5) is solved for the tie
	{ 'tc': n5_flip_tie, 'N': 5, 'qe': [ 1.0, 0.28, 0.97, 0.037, 2.0, 0.31, 7.2, 0.1, 1.4721828323228852 ] },

	// DLASQ5 sets its in/out TAU to zero (TAU < EPS*(SIGMA+TAU)/2) and DLASQ3 updates SIGMA with that zero; keeping the nonzero shift instead changes z[7] and z[28] by one ulp
	{ 'tc': n10_tau_zeroed, 'N': 10, 'qe': [ 0.7759037971496582, 0.013742121243110033, 2.720310425758362, 0.6032981841214562, 1.0236065149307252, 0.04731882806201138, 2.6397154092788697, 0.2357449206574219, 0.4332000970840454, 0.0837172364252444, 0.37637553215026853, 0.21761050135189094, 1.2987732648849488, 0.2346139523871993, 0.862424349784851, 0.00624104981898627, 1.3011593580245973, 0.010697407925129477, 2.932300066947937 ] }
];

// TESTS //

test( 'dlasq2: n0 - quick return', function t() {

	const tc = n0;
	const z = createZ( 4 );
	const info = dlasq2( 0, z, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'dlasq2: n1 - single element', function t() {

	const tc = n1;
	const z = createZ( 100, [ 4.0 ] );
	const info = dlasq2( 1, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n2 - basic 2-by-2', function t() {

	const tc = n2;
	const z = createZ( 100, [ 4.0, 1.0, 3.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n2_swap - swap case', function t() {

	const tc = n2_swap;
	const z = createZ( 100, [ 2.0, 1.0, 5.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n3_basic', function t() {

	const tc = n3_basic;
	const z = createZ( 100, [ 4.0, 1.0, 3.0, 0.5, 2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n4_basic', function t() {

	const tc = n4_basic;
	const z = createZ( 100, [ 4.0, 1.0, 3.0, 0.5, 5.0, 0.3, 2.0 ] );
	const info = dlasq2( 4, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n3_diagonal - all off-diag zero', function t() {

	const tc = n3_diagonal;
	const z = createZ( 100, [ 4.0, 0.0, 3.0, 0.0, 2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n5_basic', function t() {

	const tc = n5_basic;
	const z = createZ( 100, [ 9.0, 1.0, 8.0, 0.5, 7.0, 0.3, 6.0, 0.2, 5.0 ] );
	const info = dlasq2( 5, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n3_reversal - triggers reversal', function t() {

	const tc = n3_reversal;
	const z = createZ( 100, [ 1.0, 0.5, 2.0, 0.3, 10.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n4_identity_like', function t() {

	const tc = n4_identity_like;
	const z = createZ( 100, [ 1.0, 0.1, 1.0, 0.1, 1.0, 0.1, 1.0 ] );
	const info = dlasq2( 4, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: n2_zero_offdiag', function t() {

	const tc = n2_zero_offdiag;
	const z = createZ( 100, [ 4.0, 0.0, 3.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
});

test( 'dlasq2: special-branch inputs match the reference bit for bit', async function t() {
	const limited = await Promise.all( SPECIAL.map( function load( c ) {
		return ( c.nbigFactor === void 0 ) ? null : importWithConstants( new URL( './../lib/base.js', import.meta.url ), { 'NBIG_FACTOR': c.nbigFactor } );
	}) );
	let info;
	let tc;
	let f;
	let z;
	let i;
	for ( i = 0; i < SPECIAL.length; i++ ) {
		tc = SPECIAL[ i ].tc;
		f = ( limited[ i ] === null ) ? dlasq2 : limited[ i ].default;
		z = createZ( 4 * SPECIAL[ i ].N, SPECIAL[ i ].qe );
		info = f( SPECIAL[ i ].N, z, 1, 0 );
		assert.strictEqual( info, tc.info, tc.name + ': info' );
		assertFixtureBits( z, tc, tc.name + ': z' );
	}
});

test( 'dlasq2: on INFO = 2, stops where the reference repeats its restore pass forever (ticket 0059)', async function t() {
	// dlasq3 runs as usual on the first block, then makes no progress once the iteration moves past a split taken with SIGMA > 0, so the iteration limit is reached with a negative split marker Z(4*I0-5) under the block I0..N0. The reference's restore scan stops at that marker without moving I1, and every later pass repeats with SIGMA = -Z(4*I0-5) forever. The JS stops after the passes before the repetition: here, the first.
	const qe = [ 512.0, 524288.0, 64.0, 9.5367431640625e-7, 0.0000152587890625, 128.0, 1024.0, 256.0, 4.0 ];
	const N = 5;
	const state = {
		'first': -1,
		'snap': null
	};
	const stalled = ( await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dlasq3/lib/base.js': function stall( i0, n0Out, z, strideZ, offsetZ, ppOut, dminOut, sigmaOut, ...rest ) {
			if ( state.first < 0 ) {
				state.first = i0;
			}
			if ( state.snap === null && i0 === state.first ) {
				return dlasq3( i0, n0Out, z, strideZ, offsetZ, ppOut, dminOut, sigmaOut, ...rest );
			}
			if ( state.snap === null ) {
				state.snap = {
					'i0': i0 + 1, // dlasq3 takes i0 and n0 0-based; the checks below index 1-based
					'n0': n0Out[ 0 ] + 1,
					'sigma': sigmaOut[ 0 ],
					'z': Array.from( z )
				};
			}
		}
	}) ).default;
	const z = createZ( 4 * N, qe );
	const info = stalled( N, z, 1, 0 );
	assert.strictEqual( info, 2, 'info' );

	// The state the restore starts from (Z is 1-based here, as in the Fortran): the stall begins on a block of at most three rows, so the split checks after it do not run and nothing changes Z before the restore.
	const s = state.snap;
	const Z = [ 0 ].concat( s.z );
	const i0 = s.i0;
	const n0 = s.n0;
	assert.ok( n0 - i0 < 3 && n0 >= i0, 'block I0..N0 has 1 to 3 rows' );
	assert.ok( i0 > 1 && Z[ (4*i0) - 5 ] < 0.0, 'negative split marker under I0' );

	// The reference's first pass (label 145) with the current SIGMA:
	let tempq = Z[ (4*i0) - 3 ];
	let tempe;
	let k;
	Z[ (4*i0) - 3 ] = Z[ (4*i0) - 3 ] + s.sigma;
	for ( k = i0 + 1; k <= n0; k++ ) {
		tempe = Z[ (4*k) - 5 ];
		Z[ (4*k) - 5 ] = Z[ (4*k) - 5 ] * ( tempq / Z[ (4*k) - 7 ] );
		tempq = Z[ (4*k) - 3 ];
		Z[ (4*k) - 3 ] = Z[ (4*k) - 3 ] + s.sigma + tempe - Z[ (4*k) - 5 ];
	}

	// Its scan `DO WHILE( I1.GE.2 .AND. Z(4*I1-5).GE.ZERO )` from I1 = I0 stops at once, and the passes never write Z(4*I0-5), so it repeats with SIGMA = -Z(4*I0-5) without end. The JS returns this state, repacked:
	for ( k = 1; k <= N; k++ ) {
		Z[ (2*k) - 1 ] = Z[ (4*k) - 3 ];
		Z[ 2*k ] = ( k < n0 ) ? Z[ (4*k) - 1 ] : 0;
	}
	for ( k = 0; k < 4 * N; k++ ) {
		assert.ok( Object.is( z[ k ], Z[ k + 1 ] ), 'z[' + k + ']: expected ' + Z[ k + 1 ] + ', got ' + z[ k ] );
	}
});

// Error cases (not in Fortran fixtures, but test JS behavior)
test( 'dlasq2: throws RangeError for N<0', function t() {
	const z = createZ( 4 );
	assert.throws( function() {
		dlasq2( -1, z, 1, 0 );
	}, RangeError );
});

test( 'dlasq2: N=1 negative z returns -201', function t() {

	const z = createZ( 100, [ -1.0 ] );
	const info = dlasq2( 1, z, 1, 0 );
	assert.strictEqual( info, -201 );
});

test( 'dlasq2: N=2 negative z(2) returns -202', function t() {

	const z = createZ( 100, [ 4.0, -1.0, 3.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, -202 );
});

test( 'dlasq2: N=2 negative z(3) returns -203', function t() {

	const z = createZ( 100, [ 4.0, 1.0, -3.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, -203 );
});

test( 'dlasq2: N=2 negative z(1) returns -201', function t() {

	const z = createZ( 100, [ -4.0, 1.0, 3.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, -201 );
});

test( 'dlasq2: N=2 s>t branch', function t() {

	const z = createZ( 100, [ 1.0, 10.0, 1.0 ] );
	const info = dlasq2( 2, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assertClose( z[ 0 ], 11.916079783099615, 1e-14, 'd[0]' );
	assertClose( z[ 1 ], 0.08392021690038397, 1e-14, 'd[1]' );
});

test( 'dlasq2: N>=3 negative diagonal returns error', function t() {

	const z = createZ( 100, [ 4.0, 1.0, -3.0, 0.5, 2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, -203 );
});

test( 'dlasq2: N>=3 negative off-diagonal returns error', function t() {

	const z = createZ( 100, [ 4.0, -1.0, 3.0, 0.5, 2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, -202 );
});

test( 'dlasq2: N>=3 negative last diagonal returns error', function t() {

	const z = createZ( 100, [ 4.0, 1.0, 3.0, 0.5, -2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, -205 );
});

test( 'dlasq2: n5_split - matrix with zero off-diagonal (split)', function t() {

	const z = createZ( 100, [ 9.0, 1.0, 8.0, 0.0, 7.0, 0.5, 6.0, 0.3, 5.0 ] );
	const info = dlasq2( 5, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
	assert.ok( z[ 1 ] >= z[ 2 ], 'd[1] >= d[2]' );
});

test( 'dlasq2: n3_tiny_offdiag - nearly diagonal', function t() {

	const z = createZ( 100, [ 4.0, 1e-20, 3.0, 1e-20, 2.0 ] );
	const info = dlasq2( 3, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assertClose( z[ 0 ], 4.0, 1e-10, 'd[0]' );
	assertClose( z[ 1 ], 3.0, 1e-10, 'd[1]' );
	assertClose( z[ 2 ], 2.0, 1e-10, 'd[2]' );
});

test( 'dlasq2: n4_ascending - ascending diagonals trigger aggressive dqds', function t() { // eslint-disable-line max-len

	const z = createZ( 100, [ 1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 10.0 ] );
	const info = dlasq2( 4, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
});

test( 'dlasq2: n8_ascending - ascending pattern for aggressive dqds', function t() { // eslint-disable-line max-len

	const z = createZ( 200, [
		0.1,
		0.5,
		0.2,
		0.5,
		0.3,
		0.5,
		0.5,
		0.5,
		1.0,
		0.5,
		2.0,
		0.5,
		5.0,
		0.5,
		10.0
	]);
	const info = dlasq2( 8, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
});

test( 'dlasq2: n10_ascending - larger ascending for aggressive dqds reversal', function t() { // eslint-disable-line max-len
	let i;

	const vals = [];
	for ( i = 0; i < 9; i++ ) {
		vals.push( ( i + 1 ) * 0.01 );
		vals.push( 0.01 );
	}
	vals.push( 100.0 );
	const z = createZ( 200, vals );
	const info = dlasq2( 10, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
});

test( 'dlasq2: n6_tiny_then_large - triggers aggressive dqds pp=2 reversal', function t() { // eslint-disable-line max-len

	const z = createZ( 200, [ 0.001, 0.1, 0.001, 0.1, 0.001, 0.1, 0.001, 0.1, 0.001, 0.1, 100.0 ] ); // eslint-disable-line max-len
	const info = dlasq2( 6, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
});

test( 'dlasq2: n8_graded - graded matrix for aggressive dqds', function t() {

	const z = createZ( 200, [
		1e-8,
		1e-4,
		1e-6,
		1e-4,
		1e-4,
		1e-4,
		1e-2,
		1e-4,
		1.0,
		1e-4,
		1e2,
		1e-4,
		1e4,
		1e-4,
		1e6
	]);
	const info = dlasq2( 8, z, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( z[ 0 ] >= z[ 1 ], 'd[0] >= d[1]' );
});

test( 'dlasq2: mid-iteration split (negligible interior e) restarts at the split block, not at row 1', function t() {
	// Interior e's of 1e-200 are not removed by the initial dqd split check, but become negligible during dqds, so the split loop marks them with -SIGMA. On the next outer pass, the scan for the last unreduced block must stop at that marker (I0 = I4/4 > 1); restarting from row 1 would run dqds across the negative marker and corrupt the eigenvalues.
	const qe = [ 3.0, 1e-200, 3.0, 4.0, 9.0, 1.0, 7.0, 2.0, 5.0, 1e-200, 9.0, 5.0, 10.0, 1.0, 3.0 ]; // eslint-disable-line max-len
	const expected = jacobiEigs( qe );
	const z = createZ( 32, qe );
	let trace = 0.0;
	let i;
	const info = dlasq2( 8, z, 1, 0 );
	assert.strictEqual( info, 0 );
	for ( i = 0; i < qe.length; i++ ) {
		trace += qe[ i ];
	}
	for ( i = 0; i < 8; i++ ) {
		assertClose( z[ i ], expected[ i ], 1e-13, 'eig[' + i + ']' );
		assert.ok( z[ i ] > 0.0, 'eig[' + i + '] positive' );
	}
	// The isolated 1-by-1 block contributes its q exactly (up to rounding).
	assertClose( z[ 5 ], 3.0, 1e-14, 'isolated q' );
	assertClose( z[ 16 ], trace, 1e-14, 'trace' );
	assertClose( z[ 17 ], trace, 1e-13, 'sum of eigenvalues' );
});

// The INFO = 2 exit (dqds iteration limit) cannot be reached by any known
// input, so the limit is set to 0 (test/harness/constants.js; ticket
// 0051). On that exit the reference "restore[s] the shift SIGMA and
// place[s] the new d's and e's in a qd array" (label 145), so its output is
// itself a valid input. Restarting from it must give the original
// eigenvalues.
test( 'dlasq2: the iteration-limit exit (INFO = 2) leaves a restartable qd array', async function t() {
	const mod = await importWithConstants( new URL( './../lib/base.js', import.meta.url ), { 'NBIG_FACTOR': 0 } );
	const qe = [ 3.0, 1.0, 4.0, 0.5, 2.0, 1.0, 5.0, 0.25, 1.0 ];
	const N = 5;
	const z = createZ( 4 * N, qe );
	const info = mod.default( N, z, 1, 0 );
	let restart;
	let info2;
	let want;
	let i;
	assert.equal( info, 2, 'info' );
	restart = createZ( 4 * N, Array.from( z.slice( 0, ( 2 * N ) - 1 ) ) );
	info2 = dlasq2( N, restart, 1, 0 );
	assert.equal( info2, 0, 'restart info' );
	want = jacobiEigs( qe );
	for ( i = 0; i < N; i++ ) {
		assertClose( restart[ i ], want[ i ], 1e-12, 'eigenvalue ' + i + ' after restart' );
	}
});
