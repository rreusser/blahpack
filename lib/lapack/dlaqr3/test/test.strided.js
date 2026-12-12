/* eslint-disable max-len, no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import dlaqr2 from './../../dlaqr2/lib/strided.js';
import dlaqr3 from './../lib/strided.js';

// FIXTURES //

import _6x6_hessenberg_nw_3 from './fixtures/6x6_hessenberg_nw_3.json' with { type: 'json' };
import _4x4_hessenberg_nw_2 from './fixtures/4x4_hessenberg_nw_2.json' with { type: 'json' };
import _4x4_hessenberg_nw_1 from './fixtures/4x4_hessenberg_nw_1.json' with { type: 'json' };
import empty_active_block from './fixtures/empty_active_block.json' with { type: 'json' };
import empty_deflation_window from './fixtures/empty_deflation_window.json' with { type: 'json' };
import _50x50_window_40 from './fixtures/50x50_window_40.json' with { type: 'json' };
import _6x6_nw_3_deflating_no_wantt_no_wantz from './fixtures/6x6_nw_3_deflating_no_wantt_no_wantz.json' with { type: 'json' };
import _6x6_ktop_2_deflating_no_wantt from './fixtures/6x6_ktop_2_deflating_no_wantt.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode dlarfg's dnrm2 (through DLAQR2's and DLAQR4's reflectors) keeps its own summation order
* (ticket 0133), so entries at rounding level differ from the reference.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

/**
* Extract NxN submatrix from column-major array with leading dimension LDA,.
* returning a column-major Float64Array with leading dimension N.
*/
function extractMatrix( arr, N, LDA ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out[ i + j * N ] = arr[ i + j * LDA ];
		}
	}
	return out;
}

/**
* Returns a column-major N-by-N matrix with the given entries.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array<Array<number>>} entries - `[ row, column, value ]` triples (0-based)
* @returns {Float64Array} matrix
*/
function fromEntries( N, entries ) {
	const out = new Float64Array( N * N );
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		out[ entries[ k ][ 0 ] + ( entries[ k ][ 1 ] * N ) ] = entries[ k ][ 2 ];
	}
	return out;
}

/**
* Returns the 6-by-6 upper Hessenberg input of the fixture's first case.
*
* @private
* @returns {Float64Array} matrix
*/
function H6x6() {
	return fromEntries( 6, [
		[ 0, 0, 4.0 ], [ 0, 1, 1.0 ], [ 0, 2, 0.5 ], [ 0, 3, 0.1 ], [ 0, 4, 0.2 ], [ 0, 5, 0.3 ],
		[ 1, 0, 1.0 ], [ 1, 1, 3.0 ], [ 1, 2, 0.8 ], [ 1, 3, 0.2 ], [ 1, 4, 0.1 ], [ 1, 5, 0.4 ],
		[ 2, 1, 0.5 ], [ 2, 2, 2.0 ], [ 2, 3, 0.7 ], [ 2, 4, 0.3 ], [ 2, 5, 0.2 ],
		[ 3, 2, 0.3 ], [ 3, 3, 1.5 ], [ 3, 4, 0.9 ], [ 3, 5, 0.1 ],
		[ 4, 3, 0.2 ], [ 4, 4, 1.0 ], [ 4, 5, 0.6 ],
		[ 5, 4, 0.1 ], [ 5, 5, 0.5 ]
	]);
}

/**
* Returns the 4-by-4 upper Hessenberg input of the fixture's second and third cases.
*
* @private
* @returns {Float64Array} matrix
*/
function H4x4() {
	return fromEntries( 4, [
		[ 0, 0, 5.0 ], [ 0, 1, 2.0 ], [ 0, 2, 0.3 ], [ 0, 3, 0.1 ],
		[ 1, 0, 1.0 ], [ 1, 1, 4.0 ], [ 1, 2, 1.5 ], [ 1, 3, 0.2 ],
		[ 2, 1, 0.8 ], [ 2, 2, 3.0 ], [ 2, 3, 1.0 ],
		[ 3, 2, 0.5 ], [ 3, 3, 2.0 ]
	]);
}

/**
* Run dlaqr3 with test parameters.
* Matrices are passed in column-major order. Returns { ns, nd, H, Z, SR, SI }.
*/
function runDlaqr3( wantt, wantz, N, ktop, kbot, nw, Hin, iloz, ihiz, lwork ) {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const MAXN = 10;
	const WORK = new Float64Array( lwork || 200 );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const WV = new Float64Array( MAXN * MAXN );
	const nh = N;
	const nv = N;
	const H = new Float64Array( MAXN * N );
	const Z = new Float64Array( MAXN * N );
	const V = new Float64Array( MAXN * MAXN );
	const T = new Float64Array( MAXN * MAXN );
	let i;

	// Copy input H (column-major with LDH=MAXN -> stride1=1, stride2=MAXN -> but we use N as LDH) // eslint-disable-line max-len

	// We store H with LDH=N (stride1=1, stride2=N) for simplicity
	for ( i = 0; i < Hin.length && i < N * N; i++ ) {
		H[ i ] = Hin[ i ];
	}

	// Z = I
	for ( i = 0; i < N; i++ ) {
		Z[ i + i * N ] = 1.0;
	}

	dlaqr3( wantt, wantz, N, ktop, kbot, nw, H, 1, N, 0, iloz, ihiz, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, N, 0, nh, T, 1, N, 0, nv, WV, 1, N, 0, WORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'ns': ns[ 0 ],
		'nd': nd[ 0 ],
		'H': H,
		'Z': Z,
		'SR': SR,
		'SI': SI
	};
}

// TESTS //

test( 'dlaqr3: 6x6 hessenberg NW=3', function t() {
	const tc = _6x6_hessenberg_nw_3;
	const N = 6;
	const result = runDlaqr3( true, true, N, 0, 5, 3, H6x6(), 0, 5 );
	assert.equal( result.ns, tc.ns, 'ns' );
	assert.equal( result.nd, tc.nd, 'nd' );
	assertFixture( result.H.subarray( 0, N * N ), extractMatrix( tc.H, N, 10 ), 1e-13, 'H' );
	assertFixture( result.Z.subarray( 0, N * N ), extractMatrix( tc.Z, N, 10 ), 1e-13, 'Z' );
	assertFixture( result.SR, new Float64Array( tc.SR ), 1e-13, 'SR' );
	assertFixture( result.SI, new Float64Array( tc.SI ), 1e-13, 'SI' );
});

test( 'dlaqr3: 4x4 hessenberg NW=2', function t() {
	const tc = _4x4_hessenberg_nw_2;
	const N = 4;
	const result = runDlaqr3( true, true, N, 0, 3, 2, H4x4(), 0, 3 );
	assert.equal( result.ns, tc.ns, 'ns' );
	assert.equal( result.nd, tc.nd, 'nd' );
	assertFixture( result.H.subarray( 0, N * N ), extractMatrix( tc.H, N, 10 ), 1e-13, 'H' );
	assertFixture( result.Z.subarray( 0, N * N ), extractMatrix( tc.Z, N, 10 ), 1e-13, 'Z' );
	assertFixture( result.SR, new Float64Array( tc.SR ), 1e-13, 'SR' );
	assertFixture( result.SI, new Float64Array( tc.SI ), 1e-13, 'SI' );
});

test( 'dlaqr3: 4x4 hessenberg NW=1', function t() {
	const tc = _4x4_hessenberg_nw_1;
	const N = 4;
	const result = runDlaqr3( true, false, N, 0, 3, 1, H4x4(), 0, 3 );
	assert.equal( result.ns, tc.ns, 'ns' );
	assert.equal( result.nd, tc.nd, 'nd' );
	assertFixture( result.H.subarray( 0, N * N ), extractMatrix( tc.H, N, 10 ), 1e-13, 'H' );
	assertFixture( result.SR, new Float64Array( tc.SR ), 1e-13, 'SR' );
	assertFixture( result.SI, new Float64Array( tc.SI ), 1e-13, 'SI' );
});

test( 'dlaqr3: a deflating window without WANTT or WANTZ updates the slab above it from row KTOP', function t() {
	const tc = _6x6_nw_3_deflating_no_wantt_no_wantz;
	const N = 6;
	const H0 = H6x6();
	let result;
	H0[ 3 + ( 2 * N ) ] = 1.0e-17;
	result = runDlaqr3( false, false, N, 0, 5, 3, H0, 0, 5 );
	assert.equal( result.ns, tc.ns, 'ns' );
	assert.equal( result.nd, tc.nd, 'nd' );
	assertFixture( result.H.subarray( 0, N * N ), extractMatrix( tc.H, N, 10 ), 1e-13, 'H' );
	assertFixture( result.SR, new Float64Array( tc.SR ), 1e-13, 'SR' );
	assertFixture( result.SI, new Float64Array( tc.SI ), 1e-13, 'SI' );
});

test( 'dlaqr3: KTOP = 1 (0-based) with a deflating window and no WANTT updates rows 1..2 above it and leaves row 0, outside the active block, unchanged', function t() {
	const tc = _6x6_ktop_2_deflating_no_wantt;
	const N = 6;
	const H0 = H6x6();
	let result;
	let j;
	H0[ 1 ] = 0.0;
	H0[ 3 + ( 2 * N ) ] = 1.0e-17;
	result = runDlaqr3( false, true, N, 1, 5, 3, H0, 0, 5 );
	assert.equal( result.ns, tc.ns, 'ns' );
	assert.equal( result.nd, tc.nd, 'nd' );
	assertFixture( result.H.subarray( 0, N * N ), extractMatrix( tc.H, N, 10 ), 1e-13, 'H' );
	assertFixture( result.Z.subarray( 0, N * N ), extractMatrix( tc.Z, N, 10 ), 1e-13, 'Z' );
	assertFixture( result.SR, new Float64Array( tc.SR ), 1e-13, 'SR' );
	assertFixture( result.SI, new Float64Array( tc.SI ), 1e-13, 'SI' );
	for ( j = 0; j < N; j++ ) {
		assert.strictEqual( result.H[ j * N ], H0[ j * N ], 'H[0,' + j + ']' );
	}
});

test( 'dlaqr3: empty active block (ktop > kbot)', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );

	const tc = empty_active_block;
	const N = 4;
	const H = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const V = new Float64Array( N * N );
	const T = new Float64Array( N * N );
	const WV = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	dlaqr3( true, false, N, 2, 1, 2, H, 1, N, 0, 0, 3, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, N, 0, N, T, 1, N, 0, N, WV, 1, N, 0, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( ns[ 0 ], tc.ns, 'ns' );
	assert.equal( nd[ 0 ], tc.nd, 'nd' );
});

test( 'dlaqr3: empty deflation window (nw < 1)', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );

	const tc = empty_deflation_window;
	const N = 4;
	const H = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const V = new Float64Array( N * N );
	const T = new Float64Array( N * N );
	const WV = new Float64Array( N * N );
	const WORK = new Float64Array( 200 );
	dlaqr3( true, false, N, 0, 3, 0, H, 1, N, 0, 0, 3, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, N, 0, N, T, 1, N, 0, N, WV, 1, N, 0, WORK, 1, 0, 200 ); // eslint-disable-line max-len
	assert.equal( ns[ 0 ], tc.ns, 'ns' );
	assert.equal( nd[ 0 ], tc.nd, 'nd' );
});

test( 'dlaqr3: WORK of exactly 2*JW matches a full workspace, and the old minimum NW throws (ticket 0096)', function t() {
	const Hin = H6x6();
	const small = runDlaqr3( true, true, 6, 0, 5, 3, Hin, 0, 5, 6 );
	const full = runDlaqr3( true, true, 6, 0, 5, 3, Hin, 0, 5 );
	assert.equal( small.ns, full.ns, 'ns' );
	assert.equal( small.nd, full.nd, 'nd' );
	assert.deepStrictEqual( Array.from( small.H ), Array.from( full.H ), 'H' );
	assert.deepStrictEqual( Array.from( small.Z ), Array.from( full.Z ), 'Z' );
	assert.throws( function throws() {
		runDlaqr3( true, true, 6, 0, 5, 3, Hin, 0, 5, 3 );
	}, RangeError );
	assert.throws( function throws() {
		runDlaqr3( true, true, 6, 0, 5, 3, Hin, 0, 5, 5 );
	}, RangeError );
});

test( 'dlaqr3: the reference minimum 2*JW suffices for a deflation window wider than 32, where DGEHRD/DORMHR would block (ticket 0100)', function t() {
	const N = 50;
	const nw = 40;
	const H0 = new Float64Array( N * N );
	let seed = 1;
	let opt;
	let lo;
	let i;
	let j;
	let k;
	let s;
	let r;
	function run( lwork ) {
		const H = new Float64Array( H0 );
		const Z = new Float64Array( N * N );
		const SR = new Float64Array( N );
		const SI = new Float64Array( N );
		const W = new Float64Array( 3 * N * N );
		const ns = new Int32Array( 1 );
		const nd = new Int32Array( 1 );
		let q;
		for ( q = 0; q < N; q++ ) {
			Z[ q + ( q * N ) ] = 1.0;
		}
		dlaqr3( true, true, N, 0, N - 1, nw, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, W, 1, N, 0, N, W, 1, N, N * N, N, W, 1, N, 2 * N * N, new Float64Array( lwork ), 1, 0 ); // eslint-disable-line max-len
		return {
			'ns': ns[ 0 ],
			'nd': nd[ 0 ],
			'H': H,
			'Z': Z,
			'SR': SR,
			'SI': SI
		};
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
			H0[ i + ( j * N ) ] = ( seed / 2147483648 ) - 0.5;
		}
	}
	opt = run( ( 33 * nw ) + 4160 );
	lo = run( 2 * nw ); // on the old code this threw (minimum 33*JW + 2080)

	// More than 32 undeflated shifts, so DGEHRD/DORMHR would take their blocked paths with room for them:
	assert.ok( opt.ns > 32, 'ns > 32 (got ' + opt.ns + ')' );
	assert.strictEqual( lo.ns, opt.ns, 'ns' );
	assert.strictEqual( lo.nd, opt.nd, 'nd' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( lo.SR[ i ] - opt.SR[ i ] ) <= 1e-10 && Math.abs( lo.SI[ i ] - opt.SI[ i ] ) <= 1e-10, 'shift ' + i );
	}

	// Similarity: Z^T * H0 * Z = H, with the minimum workspace.
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			s = 0.0;
			for ( k = 0; k < N; k++ ) {
				for ( r = 0; r < N; r++ ) {
					s += lo.Z[ k + ( i * N ) ] * H0[ k + ( r * N ) ] * lo.Z[ r + ( j * N ) ];
				}
			}
			assert.ok( Math.abs( s - lo.H[ i + ( j * N ) ] ) <= 1e-12, 'Z^T H0 Z (' + i + ',' + j + ')' );
		}
	}

	// One below the reference's minimum 2*JW throws:
	assert.throws( function throws() {
		run( ( 2 * nw ) - 1 );
	}, /WORK array must have at least 80 elements/ );
});

test( 'dlaqr3: KBOT < N with WANTT updates the columns right of the window (Z^T H0 Z = H over the whole matrix)', function t() {
	const N = 50;
	const kbot = 45;
	const H0 = new Float64Array( N * N );
	const H = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const W = new Float64Array( 3 * N * N );
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	let seed = 1;
	let i;
	let j;
	let k;
	let r;
	let v;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			seed = ( Math.imul( seed, 1103515245 ) + 12345 ) & 0x7fffffff;
			H0[ i + ( j * N ) ] = ( seed / 2147483648 ) - 0.5;
		}
		Z[ j + ( j * N ) ] = 1.0;
	}

	// Decouple the active block rows/columns 1..KBOT from the trailing rows:
	H0[ kbot + ( ( kbot - 1 ) * N ) ] = 0.0;
	H.set( H0 );
	dlaqr3( true, true, N, 0, kbot - 1, 40, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, W, 1, N, 0, N, W, 1, N, N * N, N, W, 1, N, 2 * N * N, new Float64Array( 10000 ), 1, 0 ); // eslint-disable-line max-len
	assert.ok( nd[ 0 ] > 0, 'the window deflates (nd = ' + nd[ 0 ] + ')' );
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			v = 0.0;
			for ( k = 0; k < N; k++ ) {
				for ( r = 0; r < N; r++ ) {
					v += Z[ k + ( i * N ) ] * H0[ k + ( r * N ) ] * Z[ r + ( j * N ) ];
				}
			}
			assert.ok( Math.abs( v - H[ i + ( j * N ) ] ) <= 1e-12, 'Z^T H0 Z (' + i + ',' + j + '): ' + v + ' vs ' + H[ i + ( j * N ) ] );
		}
	}
});

test( 'dlaqr3: a 40-wide window is solved by DLAHQR as in the reference, whose NMIN = ILAENV( 12, \'DLAQR3\' ) is 75 (ticket 0049)', function t() {
	const tc = _50x50_window_40;
	const N = 50;
	const H = new Float64Array( N * N );
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const W = new Float64Array( 3 * N * N );
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const SR2 = new Float64Array( N );
	const SI2 = new Float64Array( N );
	const ns2 = new Int32Array( 1 );
	const nd2 = new Int32Array( 1 );
	let seed = 1;
	let H2;
	let Z2;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			seed = ( Math.imul( seed, 1103515245 ) + 12345 ) & 0x7fffffff; // exact mod 2^31, as the fixture's INTEGER*8 LCG
			H[ i + ( j * N ) ] = ( seed / 2147483648 ) - 0.5;
		}
		Z[ j + ( j * N ) ] = 1.0;
	}
	H2 = new Float64Array( H );
	Z2 = new Float64Array( Z );
	dlaqr3( true, true, N, 0, N - 1, 40, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, W, 1, N, 0, N, W, 1, N, N * N, N, W, 1, N, 2 * N * N, new Float64Array( 10000 ), 1, 0 ); // eslint-disable-line max-len

	// The old crossover of 12 sent this window to DLAQR4, which orders the window's eigenvalues differently:
	assert.equal( ns[ 0 ], tc.ns, 'ns' );
	assert.equal( nd[ 0 ], tc.nd, 'nd' );
	assertFixture( SR, tc.SR, 1e-12, 'SR' );
	assertFixture( SI, tc.SI, 1e-12, 'SI' );

	// This window's Schur vectors are ill-conditioned: a one-ulp change to one input entry moves H and Z by about 2e-3, so in the default mode (dnrm2's own summation order, ticket 0133) H and Z agree with the reference only to that level; in the reference-exact mode, bit for bit. The old path's Schur form had the opposite signs in places (differences near 2):
	assertFixture( H, tc.H, 1e-2, 'H' );
	assertFixture( Z, tc.Z, 1e-2, 'Z' );

	// At JW <= NMIN the reference's DLAQR3 takes DLAQR2's path, so the two agree bit for bit:
	dlaqr2( true, true, N, 0, N - 1, 40, H2, 1, N, 0, 0, N - 1, Z2, 1, N, 0, ns2, nd2, SR2, 1, 0, SI2, 1, 0, W, 1, N, 0, N, W, 1, N, N * N, N, W, 1, N, 2 * N * N, new Float64Array( 10000 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( ns2[ 0 ], ns[ 0 ], 'dlaqr2 ns' );
	assert.equal( nd2[ 0 ], nd[ 0 ], 'dlaqr2 nd' );
	assert.deepStrictEqual( Array.from( H2 ), Array.from( H ), 'dlaqr2 H' );
	assert.deepStrictEqual( Array.from( Z2 ), Array.from( Z ), 'dlaqr2 Z' );
	assert.deepStrictEqual( Array.from( SR2 ), Array.from( SR ), 'dlaqr2 SR' );
	assert.deepStrictEqual( Array.from( SI2 ), Array.from( SI ), 'dlaqr2 SI' );
});

test( 'dlaqr3: ILOZ > 0 (0-based) updates Z rows ILOZ..IHIZ only, as the full update does on those rows', function t() {
	const N = 10;
	const nw = 4;
	const iloz = 3;
	const ihiz = 8;
	let seed;
	let full;
	let part;
	let H0;
	let Z0;
	let i;
	let j;

	function run( lo, hi ) {
		const H = new Float64Array( H0 );
		const Z = new Float64Array( Z0 );
		const ns = new Int32Array( 1 );
		const nd = new Int32Array( 1 );
		dlaqr3( true, true, N, 0, N - 1, nw, H, 1, N, 0, lo, hi, Z, 1, N, 0, ns, nd, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( nw * nw ), 1, nw, 0, nw, new Float64Array( nw * nw ), 1, nw, 0, N, new Float64Array( N * nw ), 1, N, 0, new Float64Array( 1000 ), 1, 0 ); // eslint-disable-line max-len
		return {
			'nd': nd[ 0 ],
			'Z': Z
		};
	}

	seed = 7;
	H0 = new Float64Array( N * N );
	Z0 = new Float64Array( N * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
			Z0[ i + ( j * N ) ] = ( seed / 2147483648 ) - 0.5;
			if ( i <= j + 1 ) {
				H0[ i + ( j * N ) ] = Z0[ i + ( j * N ) ];
			}
		}
	}

	// A negligible spike H(KWTOP,KWTOP-1) deflates the whole window, so Z(:,KWTOP:KBOT) is multiplied by V:
	H0[ 6 + ( 5 * N ) ] = 1e-20;
	full = run( 0, N - 1 );
	part = run( iloz, ihiz );
	assert.strictEqual( part.nd, nw, 'nd' );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i < iloz || i > ihiz || j < N - nw ) {
				assert.strictEqual( part.Z[ i + ( j * N ) ], Z0[ i + ( j * N ) ], 'Z(' + i + ',' + j + ') untouched' );
			} else {
				assert.strictEqual( part.Z[ i + ( j * N ) ], full.Z[ i + ( j * N ) ], 'Z(' + i + ',' + j + ') updated' );
				assert.notStrictEqual( part.Z[ i + ( j * N ) ], Z0[ i + ( j * N ) ], 'Z(' + i + ',' + j + ') changed' );
			}
		}
	}
});
