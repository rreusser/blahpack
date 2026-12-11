// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqr2 from './../lib/strided.js';
import dlaqr3 from './../../dlaqr3/lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import _6x6_hessenberg_nw_3 from './fixtures/6x6_hessenberg_nw_3.json' with { type: 'json' };
import _4x4_hessenberg_nw_2 from './fixtures/4x4_hessenberg_nw_2.json' with { type: 'json' };
import _4x4_nw_1_no_wantz from './fixtures/4x4_nw_1_no_wantz.json' with { type: 'json' };
import edge_case_ktop___kbot from './fixtures/edge_case_ktop___kbot.json' with { type: 'json' };
import _8x8_hessenberg_nw_4_partial from './fixtures/8x8_hessenberg_nw_4_partial.json' with { type: 'json' };
import _6x6_with_deflation from './fixtures/6x6_with_deflation.json' with { type: 'json' };
import _6x6_full_window from './fixtures/6x6_full_window.json' with { type: 'json' };
import _10x10_nw_5 from './fixtures/10x10_nw_5.json' with { type: 'json' };
import _10x10_nw_8_large_window from './fixtures/10x10_nw_8_large_window.json' with { type: 'json' };
import _6x6_nw_4_no_wantt_no_wantz from './fixtures/6x6_nw_4_no_wantt_no_wantz.json' with { type: 'json' };
import _8x8_nw_6_nearly_deflated from './fixtures/8x8_nw_6_nearly_deflated.json' with { type: 'json' };
import _6x6_nw_2_complex_pair from './fixtures/6x6_nw_2_complex_pair.json' with { type: 'json' };
import deflation_boundary_1 from './fixtures/deflation_boundary_1.json' with { type: 'json' };
import deflation_boundary_2 from './fixtures/deflation_boundary_2.json' with { type: 'json' };
import deflation_boundary_3 from './fixtures/deflation_boundary_3.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };
import batteryDnrm2 from './fixtures/battery_dnrm2.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Verifies that a column-major NxN matrix is orthogonal (Z^T * Z ~ I).
*/
function verifyOrthogonal( Z, N, tol, msg ) {
	let i, j, k, sum;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( k = 0; k < N; k++ ) {
				sum += Z[ k + i * N ] * Z[ k + j * N ];
			}
			const expected = ( i === j ) ? 1.0 : 0.0;
			assertClose( sum, expected, tol, msg + ' ZtZ(' + i + ',' + j + ')' );
		}
	}
}

/**
* Runs dlaqr2 with the given parameters and returns results.
*/
function runDlaqr2( N, KTOP, KBOT, NW, Hin, Zin, WANTT, WANTZ, ILOZ, IHIZ, LWORK ) {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const NH = N;
	const NV = N;
	const lwork = LWORK || 200;
	const H = new Float64Array( Hin );
	const Z = new Float64Array( Zin );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const V = new Float64Array( N * N );
	const T = new Float64Array( N * N );
	const WV = new Float64Array( N * N );
	const WORK = new Float64Array( lwork );

	// Column-major: strideH1=1, strideH2=N
	dlaqr2( WANTT, WANTZ, N, KTOP, KBOT, NW, H, 1, N, 0, ILOZ, IHIZ, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, N, 0, NH, T, 1, N, 0, NV, WV, 1, N, 0, WORK, 1, 0 );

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

test( 'dlaqr2: 6x6 hessenberg NW=3', function t() {
	const tc = _6x6_hessenberg_nw_3;
	const N = 6;
	// Fixture H/Z are packed NxN (print_matrix packs them)
	const Hin = new Float64Array( tc.H );
	const Zin = new Float64Array( tc.Z );

	// Build input (before dlaqr2 call)
	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 4.0; H0[ 0 + 1*N ] = 1.0; H0[ 0 + 2*N ] = 0.5; H0[ 0 + 3*N ] = 0.1; H0[ 0 + 4*N ] = 0.2; H0[ 0 + 5*N ] = 0.3;
	H0[ 1 + 0*N ] = 1.0; H0[ 1 + 1*N ] = 3.0; H0[ 1 + 2*N ] = 0.8; H0[ 1 + 3*N ] = 0.2; H0[ 1 + 4*N ] = 0.1; H0[ 1 + 5*N ] = 0.4;
	H0[ 2 + 1*N ] = 0.5; H0[ 2 + 2*N ] = 2.0; H0[ 2 + 3*N ] = 0.7; H0[ 2 + 4*N ] = 0.3; H0[ 2 + 5*N ] = 0.2;
	H0[ 3 + 2*N ] = 0.3; H0[ 3 + 3*N ] = 1.5; H0[ 3 + 4*N ] = 0.9; H0[ 3 + 5*N ] = 0.1;
	H0[ 4 + 3*N ] = 0.2; H0[ 4 + 4*N ] = 1.0; H0[ 4 + 5*N ] = 0.6;
	H0[ 5 + 4*N ] = 0.1; H0[ 5 + 5*N ] = 0.5;

	const Z0 = new Float64Array( N * N );
	for ( let ii = 0; ii < N; ii++ ) Z0[ ii + ii*N ] = 1.0;

	const r = runDlaqr2( N, 0, 5, 3, H0, Z0, true, true, 0, 5 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), Array.from( Hin ), 1e-12, 'H' );
	assertArrayClose( Array.from( r.Z ), Array.from( Zin ), 1e-12, 'Z' );
	assertArrayClose( Array.from( r.SR ), tc.SR.slice( 0, N ), 1e-12, 'SR' );
	assertArrayClose( Array.from( r.SI ), tc.SI.slice( 0, N ), 1e-12, 'SI' );
});

test( 'dlaqr2: 4x4 hessenberg NW=2', function t() {
	const tc = _4x4_hessenberg_nw_2;
	const N = 4;
	const Hin = new Float64Array( tc.H );

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 5.0; H0[ 0 + 1*N ] = 2.0; H0[ 0 + 2*N ] = 0.3; H0[ 0 + 3*N ] = 0.1;
	H0[ 1 + 0*N ] = 1.0; H0[ 1 + 1*N ] = 4.0; H0[ 1 + 2*N ] = 1.5; H0[ 1 + 3*N ] = 0.2;
	H0[ 2 + 1*N ] = 0.8; H0[ 2 + 2*N ] = 3.0; H0[ 2 + 3*N ] = 1.0;
	H0[ 3 + 2*N ] = 0.5; H0[ 3 + 3*N ] = 2.0;

	const Z0 = new Float64Array( N * N );
	for ( let ii = 0; ii < N; ii++ ) Z0[ ii + ii*N ] = 1.0;

	const r = runDlaqr2( N, 0, 3, 2, H0, Z0, true, true, 0, 3 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), Array.from( Hin ), 1e-12, 'H' );
	assertArrayClose( Array.from( r.SR ), tc.SR.slice( 0, N ), 1e-12, 'SR' );
	assertArrayClose( Array.from( r.SI ), tc.SI.slice( 0, N ), 1e-12, 'SI' );
});

test( 'dlaqr2: 4x4 NW=1 no wantz', function t() {
	const tc = _4x4_nw_1_no_wantz;
	const N = 4;
	const Hin = new Float64Array( tc.H );

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 5.0; H0[ 0 + 1*N ] = 2.0; H0[ 0 + 2*N ] = 0.3; H0[ 0 + 3*N ] = 0.1;
	H0[ 1 + 0*N ] = 1.0; H0[ 1 + 1*N ] = 4.0; H0[ 1 + 2*N ] = 1.5; H0[ 1 + 3*N ] = 0.2;
	H0[ 2 + 1*N ] = 0.8; H0[ 2 + 2*N ] = 3.0; H0[ 2 + 3*N ] = 1.0;
	H0[ 3 + 2*N ] = 0.5; H0[ 3 + 3*N ] = 2.0;

	const Z0 = new Float64Array( N * N );

	const r = runDlaqr2( N, 0, 3, 1, H0, Z0, true, false, 0, 3 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), Array.from( Hin ), 1e-12, 'H' );
	assertArrayClose( Array.from( r.SR ), tc.SR.slice( 0, N ), 1e-12, 'SR' );
	assertArrayClose( Array.from( r.SI ), tc.SI.slice( 0, N ), 1e-12, 'SI' );
});

test( 'dlaqr2: edge case ktop > kbot', function t() {
	const tc = edge_case_ktop___kbot;
	const N = 4;
	const H0 = new Float64Array( N * N );
	const Z0 = new Float64Array( N * N );

	const r = runDlaqr2( N, 2, 1, 2, H0, Z0, true, false, 0, N - 1 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
});

test( 'dlaqr2: 8x8 hessenberg NW=4 partial', function t() {
	const tc = _8x8_hessenberg_nw_4_partial;
	const N = 8;
	const Hin = new Float64Array( tc.H );
	const Zin = new Float64Array( tc.Z );

	// Build input
	const H0 = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		H0[ i + i*N ] = ( N + 1 - (i+1) ) * 1.5;
		if ( i + 1 < N ) {
			H0[ i + (i+1)*N ] = 0.5;
			H0[ i+1 + i*N ] = 0.3;
		}
		if ( i + 2 < N ) {
			H0[ i + (i+2)*N ] = 0.1;
		}
	}

	const Z0 = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) Z0[ i + i*N ] = 1.0;

	const r = runDlaqr2( N, 1, 6, 4, H0, Z0, true, true, 0, 7 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), Array.from( Hin ), 1e-10, 'H' );
	assertArrayClose( Array.from( r.Z ), Array.from( Zin ), 1e-10, 'Z' );
	assertArrayClose( Array.from( r.SR ), tc.SR.slice( 0, N ), 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ), tc.SI.slice( 0, N ), 1e-10, 'SI' );
});

test( 'dlaqr2: 6x6 with deflation', function t() {
	const tc = _6x6_with_deflation;
	const N = 6;

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 10.0; H0[ 0 + 1*N ] = 1.0;  H0[ 0 + 2*N ] = 0.5; H0[ 0 + 3*N ] = 0.1;    H0[ 0 + 4*N ] = 0.2;  H0[ 0 + 5*N ] = 0.3;
	H0[ 1 + 0*N ] = 2.0;  H0[ 1 + 1*N ] = 8.0;  H0[ 1 + 2*N ] = 0.8; H0[ 1 + 3*N ] = 0.2;    H0[ 1 + 4*N ] = 0.1;  H0[ 1 + 5*N ] = 0.4;
	H0[ 2 + 1*N ] = 1.5;  H0[ 2 + 2*N ] = 6.0;  H0[ 2 + 3*N ] = 0.7; H0[ 2 + 4*N ] = 0.3;    H0[ 2 + 5*N ] = 0.2;
	H0[ 3 + 2*N ] = 1.0;  H0[ 3 + 3*N ] = 4.0;  H0[ 3 + 4*N ] = 0.9; H0[ 3 + 5*N ] = 0.1;
	H0[ 4 + 3*N ] = 1e-14; H0[ 4 + 4*N ] = 3.0; H0[ 4 + 5*N ] = 0.6;
	H0[ 5 + 4*N ] = 1e-15; H0[ 5 + 5*N ] = 1.0;

	const Z0 = new Float64Array( N * N );
	for ( let ii = 0; ii < N; ii++ ) Z0[ ii + ii*N ] = 1.0;

	const r = runDlaqr2( N, 0, 5, 3, H0, Z0, true, true, 0, 5 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	// Check SR/SI in the kwtop..kbot range (indices 3..5 for kwtop=4, kbot=6)
	assertArrayClose( Array.from( r.SR ).slice( 3, 6 ), tc.SR.slice( 3, 6 ), 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ).slice( 3, 6 ), tc.SI.slice( 3, 6 ), 1e-10, 'SI' );
	// Verify orthogonality of Z: Z^T * Z should be close to I
	verifyOrthogonal( r.Z, N, 1e-10, 'Z orthogonal' );
});

test( 'dlaqr2: 6x6 full window', function t() {
	const tc = _6x6_full_window;
	const N = 6;

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 10.0; H0[ 0 + 1*N ] = 1.0;  H0[ 0 + 2*N ] = 0.5; H0[ 0 + 3*N ] = 0.1;    H0[ 0 + 4*N ] = 0.2;  H0[ 0 + 5*N ] = 0.3;
	H0[ 1 + 0*N ] = 2.0;  H0[ 1 + 1*N ] = 8.0;  H0[ 1 + 2*N ] = 0.8; H0[ 1 + 3*N ] = 0.2;    H0[ 1 + 4*N ] = 0.1;  H0[ 1 + 5*N ] = 0.4;
	H0[ 2 + 1*N ] = 1.5;  H0[ 2 + 2*N ] = 6.0;  H0[ 2 + 3*N ] = 0.7; H0[ 2 + 4*N ] = 0.3;    H0[ 2 + 5*N ] = 0.2;
	H0[ 3 + 2*N ] = 1.0;  H0[ 3 + 3*N ] = 4.0;  H0[ 3 + 4*N ] = 0.9; H0[ 3 + 5*N ] = 0.1;
	H0[ 4 + 3*N ] = 1e-14; H0[ 4 + 4*N ] = 3.0; H0[ 4 + 5*N ] = 0.6;
	H0[ 5 + 4*N ] = 1e-15; H0[ 5 + 5*N ] = 1.0;

	const Z0 = new Float64Array( N * N );
	for ( let ii = 0; ii < N; ii++ ) Z0[ ii + ii*N ] = 1.0;

	const r = runDlaqr2( N, 0, 5, 6, H0, Z0, true, true, 0, 5 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	// For full window with full deflation, compare sorted eigenvalues
	const srJS = Array.from( r.SR ).slice().sort();
	const srFort = tc.SR.slice( 0, N ).slice().sort();
	assertArrayClose( srJS, srFort, 1e-10, 'SR sorted' );
	verifyOrthogonal( r.Z, N, 1e-10, 'Z orthogonal' );
});

test( 'dlaqr2: 10x10 NW=5', function t() {
	const tc = _10x10_nw_5;
	const N = 10;

	const H0 = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		H0[ i + i*N ] = ( N + 1 - ( i + 1 ) ) * 2.0;
		if ( i + 1 < N ) {
			H0[ ( i + 1 ) + i*N ] = 0.8;
			H0[ i + ( i + 1 )*N ] = 0.6;
		}
		if ( i + 2 < N ) {
			H0[ i + ( i + 2 )*N ] = 0.15;
		}
	}

	const Z0 = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) Z0[ i + i*N ] = 1.0;

	const r = runDlaqr2( N, 0, 9, 5, H0, Z0, true, true, 0, 9 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-10, 'H' );
	assertArrayClose( Array.from( r.Z ), tc.Z, 1e-10, 'Z' );
	assertArrayClose( Array.from( r.SR ).slice( 0, N ), tc.SR, 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ).slice( 0, N ), tc.SI, 1e-10, 'SI' );
});

test( 'dlaqr2: 10x10 NW=8 large window', function t() {
	const tc = _10x10_nw_8_large_window;
	const N = 10;

	const H0 = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		H0[ i + i*N ] = ( i + 1 ) * 0.5 + 2.0;
		if ( i + 1 < N ) {
			H0[ ( i + 1 ) + i*N ] = 1.5;
			H0[ i + ( i + 1 )*N ] = 0.8;
		}
		if ( i + 2 < N ) {
			H0[ i + ( i + 2 )*N ] = 0.3;
		}
	}

	const Z0 = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) Z0[ i + i*N ] = 1.0;

	const r = runDlaqr2( N, 0, 9, 8, H0, Z0, true, true, 0, 9 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-10, 'H' );
	assertArrayClose( Array.from( r.Z ), tc.Z, 1e-10, 'Z' );
	assertArrayClose( Array.from( r.SR ).slice( 0, N ), tc.SR, 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ).slice( 0, N ), tc.SI, 1e-10, 'SI' );
});

test( 'dlaqr2: 6x6 NW=4 no wantt no wantz', function t() {
	const tc = _6x6_nw_4_no_wantt_no_wantz;
	const N = 6;

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 4.0; H0[ 0 + 1*N ] = 1.0; H0[ 0 + 2*N ] = 0.5; H0[ 0 + 3*N ] = 0.1; H0[ 0 + 4*N ] = 0.2; H0[ 0 + 5*N ] = 0.3;
	H0[ 1 + 0*N ] = 1.0; H0[ 1 + 1*N ] = 3.0; H0[ 1 + 2*N ] = 0.8; H0[ 1 + 3*N ] = 0.2; H0[ 1 + 4*N ] = 0.1; H0[ 1 + 5*N ] = 0.4;
	H0[ 2 + 1*N ] = 0.5; H0[ 2 + 2*N ] = 2.0; H0[ 2 + 3*N ] = 0.7; H0[ 2 + 4*N ] = 0.3; H0[ 2 + 5*N ] = 0.2;
	H0[ 3 + 2*N ] = 0.3; H0[ 3 + 3*N ] = 1.5; H0[ 3 + 4*N ] = 0.9; H0[ 3 + 5*N ] = 0.1;
	H0[ 4 + 3*N ] = 0.2; H0[ 4 + 4*N ] = 1.0; H0[ 4 + 5*N ] = 0.6;
	H0[ 5 + 4*N ] = 0.1; H0[ 5 + 5*N ] = 0.5;

	const Z0 = new Float64Array( N * N );

	const r = runDlaqr2( N, 0, 5, 4, H0, Z0, false, false, 0, 5 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-10, 'H' );
	assertArrayClose( Array.from( r.SR ).slice( 0, N ), tc.SR, 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ).slice( 0, N ), tc.SI, 1e-10, 'SI' );
});

test( 'dlaqr2: 8x8 NW=6 nearly deflated', function t() {
	const tc = _8x8_nw_6_nearly_deflated;
	const N = 8;

	const H0 = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		H0[ i + i*N ] = ( i + 1 ) * 3.0;
		if ( i + 1 < N ) {
			H0[ i + ( i + 1 )*N ] = 1.0;
		}
		if ( i > 0 && i <= 4 ) {
			H0[ i + ( i - 1 )*N ] = 0.8;
		}
	}
	// Tiny subdiag entries near bottom
	H0[ 5 + 4*N ] = 1e-15;
	H0[ 6 + 5*N ] = 1e-14;
	H0[ 7 + 6*N ] = 1e-13;

	const Z0 = new Float64Array( N * N );
	for ( i = 0; i < N; i++ ) Z0[ i + i*N ] = 1.0;

	const r = runDlaqr2( N, 0, 7, 6, H0, Z0, true, true, 0, 7 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	// Verify at least some deflation occurred
	assert.ok( r.nd > 0, 'should have some deflation with tiny subdiag entries' );
	verifyOrthogonal( r.Z, N, 1e-10, 'Z orthogonal' );
});

test( 'dlaqr2: 6x6 NW=2 complex pair', function t() {
	const tc = _6x6_nw_2_complex_pair;
	const N = 6;

	const H0 = new Float64Array( N * N );
	H0[ 0 + 0*N ] = 10.0; H0[ 0 + 1*N ] = 1.0;  H0[ 0 + 2*N ] = 0.5;  H0[ 0 + 3*N ] = 0.2; H0[ 0 + 4*N ] = 0.1;  H0[ 0 + 5*N ] = 0.05;
	H0[ 1 + 0*N ] = 0.5;  H0[ 1 + 1*N ] = 8.0;  H0[ 1 + 2*N ] = 1.0;  H0[ 1 + 3*N ] = 0.3; H0[ 1 + 4*N ] = 0.2;  H0[ 1 + 5*N ] = 0.1;
	H0[ 2 + 1*N ] = 0.3;  H0[ 2 + 2*N ] = 6.0;  H0[ 2 + 3*N ] = 0.8;  H0[ 2 + 4*N ] = 0.3; H0[ 2 + 5*N ] = 0.15;
	H0[ 3 + 2*N ] = 0.2;  H0[ 3 + 3*N ] = 4.0;  H0[ 3 + 4*N ] = 1.0;  H0[ 3 + 5*N ] = 0.2;
	H0[ 4 + 3*N ] = 0.1;  H0[ 4 + 4*N ] = 1.0;  H0[ 4 + 5*N ] = 4.0;
	H0[ 5 + 4*N ] = -1.0; H0[ 5 + 5*N ] = 1.0;

	const Z0 = new Float64Array( N * N );
	for ( let ii = 0; ii < N; ii++ ) Z0[ ii + ii*N ] = 1.0;

	const r = runDlaqr2( N, 0, 5, 2, H0, Z0, true, true, 0, 5 );

	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-10, 'H' );
	assertArrayClose( Array.from( r.Z ), tc.Z, 1e-10, 'Z' );
	assertArrayClose( Array.from( r.SR ).slice( 0, N ), tc.SR, 1e-10, 'SR' );
	assertArrayClose( Array.from( r.SI ).slice( 0, N ), tc.SI, 1e-10, 'SI' );
});

test( 'dlaqr2: WORK of exactly 2*JW matches the fixture, and the old minimum NW throws (ticket 0096)', function t() {
	const tc = _6x6_hessenberg_nw_3;
	const N = 6;
	const H0 = new Float64Array( N * N );
	const Z0 = new Float64Array( N * N );
	let r;
	let i;
	H0[ 0 + 0*N ] = 4.0; H0[ 0 + 1*N ] = 1.0; H0[ 0 + 2*N ] = 0.5; H0[ 0 + 3*N ] = 0.1; H0[ 0 + 4*N ] = 0.2; H0[ 0 + 5*N ] = 0.3;
	H0[ 1 + 0*N ] = 1.0; H0[ 1 + 1*N ] = 3.0; H0[ 1 + 2*N ] = 0.8; H0[ 1 + 3*N ] = 0.2; H0[ 1 + 4*N ] = 0.1; H0[ 1 + 5*N ] = 0.4;
	H0[ 2 + 1*N ] = 0.5; H0[ 2 + 2*N ] = 2.0; H0[ 2 + 3*N ] = 0.7; H0[ 2 + 4*N ] = 0.3; H0[ 2 + 5*N ] = 0.2;
	H0[ 3 + 2*N ] = 0.3; H0[ 3 + 3*N ] = 1.5; H0[ 3 + 4*N ] = 0.9; H0[ 3 + 5*N ] = 0.1;
	H0[ 4 + 3*N ] = 0.2; H0[ 4 + 4*N ] = 1.0; H0[ 4 + 5*N ] = 0.6;
	H0[ 5 + 4*N ] = 0.1; H0[ 5 + 5*N ] = 0.5;
	for ( i = 0; i < N; i++ ) {
		Z0[ i + ( i * N ) ] = 1.0;
	}

	// JW = min( NW, KBOT-KTOP+1 ) = 3; the reflector takes WORK(1:3) and DLARF/DGEHRD/DORMHR use WORK(4:6):
	r = runDlaqr2( N, 0, 5, 3, H0, Z0, true, true, 0, 5, 6 );
	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-12, 'H' );
	assertArrayClose( Array.from( r.Z ), tc.Z, 1e-12, 'Z' );

	// The old minimum ( NW = 3 ) was accepted and left NaN in H:
	assert.throws( function throws() {
		runDlaqr2( N, 0, 5, 3, H0, Z0, true, true, 0, 5, 3 );
	}, RangeError );
	assert.throws( function throws() {
		runDlaqr2( N, 0, 5, 3, H0, Z0, true, true, 0, 5, 5 );
	}, RangeError );
});

test( 'dlaqr2: the reference minimum 2*JW suffices for a deflation window wider than 32, where DGEHRD/DORMHR would block (ticket 0100)', function t() {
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
		dlaqr2( true, true, N, 0, N - 1, nw, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, W, 1, N, 0, N, W, 1, N, N * N, N, W, 1, N, 2 * N * N, new Float64Array( lwork ), 1, 0 ); // eslint-disable-line max-len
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

test( 'dlaqr2: 5x5 NW=3, a huge deflated eigenvalue whose Schur vector mixes all rows (the spike reflection updates every row of V)', function t() {
	const tc = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlaqr2.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) { // eslint-disable-line max-len
		return JSON.parse( line );
	}).find( function find( c ) {
		return c.name === '5x5 NW=3 huge deflated eigenvalue, mixed Schur vectors';
	});
	const N = 5;
	const Z0 = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Z0[ i + ( i * N ) ] = 1.0;
	}

	// Column-major; the window H(3:5,3:5) has eigenvalues near 1e10, and the spike is H(3,2) = 1e-8:
	const H0 = new Float64Array( [ 1.0, 0.5, 0.0, 0.0, 0.0, 2.0, 1.5, 1.0e-8, 0.0, 0.0, 3.0, 4.0, 3333333335.0, 4714045207.0, 0.0, 4.0, 5.0, 4714045207.0, 6666666667.0, 1.0, 5.0, 6.0, 0.5, 0.7, 3.0 ] ); // eslint-disable-line max-len
	const r = runDlaqr2( N, 0, N - 1, 3, H0, Z0, true, true, 0, N - 1 );
	assert.strictEqual( r.ns, tc.ns, 'ns' );
	assert.strictEqual( r.nd, tc.nd, 'nd' );
	assertArrayClose( Array.from( r.H ), tc.H, 1e-12, 'H' );
	assertArrayClose( Array.from( r.Z ), tc.Z, 1e-12, 'Z' );
	assertArrayClose( Array.from( r.SR ), tc.SR, 1e-12, 'SR' );
	assertArrayClose( Array.from( r.SI ), tc.SI, 1e-12, 'SI' );
});

test( 'dlaqr2: deflation tests decide at their boundaries (spike = ULP*FOO exactly deflates)', function t() {
	// N = 4, KTOP = 1, KBOT = 4. Case 1: NW = 1 and |H(4,3)| = ULP*|H(4,4)|. Case 2: NW = 2, the window H(3:4,3:4) is upper triangular (identity Schur vectors) and |H(3,2)| = ULP*|H(3,3)|. Case 3: NW = 2, the window is a standardized 2-by-2 block (identity Schur vectors) and |H(3,2)| = ULP*FOO with FOO = |T(2,2)| + SQRT(|T(2,1)|)*SQRT(|T(1,2)|) = 4. The reference deflates all three.
	const cases = [
		[ 1, deflation_boundary_1, [ 0.5, 3.0, 1.0, Math.pow( 2.0, -52 ), 1.0 ] ],
		[ 2, deflation_boundary_2, [ Math.pow( 2.0, -52 ), 1.0, 1.0, 0.0, 2.0 ] ],
		[ 2, deflation_boundary_3, [ Math.pow( 2.0, -50 ), 2.0, -4.0, 1.0, 2.0 ] ]
	]; // NW, fixture, [ H(3,2), H(3,3), H(3,4), H(4,3), H(4,4) ]
	const N = 4;
	let tc;
	let H0;
	let Z0;
	let p;
	let r;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ][ 1 ];
		p = cases[ i ][ 2 ];
		H0 = new Float64Array( [ 5.0, 1.0, 0.0, 0.0, 2.0, 4.0, p[ 0 ], 0.0, 0.5, 1.5, p[ 1 ], p[ 3 ], 0.25, 0.75, p[ 2 ], p[ 4 ] ] ); // eslint-disable-line max-len
		Z0 = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 ] );
		r = runDlaqr2( N, 0, N - 1, cases[ i ][ 0 ], H0, Z0, true, true, 0, N - 1 );
		assert.strictEqual( r.ns, tc.ns, tc.name + ': ns' );
		assert.strictEqual( r.nd, tc.nd, tc.name + ': nd' );
		assertArrayClose( Array.from( r.H ), tc.H, 0.0, tc.name + ': H' );
		assertArrayClose( Array.from( r.Z ), tc.Z, 0.0, tc.name + ': Z' );
		assertArrayClose( Array.from( r.SR ), tc.SR, 0.0, tc.name + ': SR' );
		assertArrayClose( Array.from( r.SI ), tc.SI, 0.0, tc.name + ': SI' );
	}
});

test( 'dlaqr2: reference battery (windows with partial, full and no deflation; sorting; slab updates in NH/NV chunks; every output bit for bit)', function t() {
	// `fixtures/battery.json`: cases from the LCG sweep in test/fortran/test_dlaqr2.f90, plus battery_skew_pair (a skew-symmetric tridiagonal window whose undeflated Schur form has a 2-by-2 block with an exactly zero diagonal, compared in the bubble sort). Each case gives N, KTOP, KBOT, NW, WANTT, WANTZ, ILOZ, IHIZ, NH, NV and the input H0; Z(i,j) = 1/(i+j) (1-based) on entry, and T, V and WV start as 7.0 everywhere (workspace contents are arbitrary on entry), with leading dimension N+2.
	let ldw;
	let jw;
	let WV;
	let SR;
	let SI;
	let tc;
	let nd;
	let ns;
	let H;
	let Z;
	let T;
	let V;
	let W;
	let N;
	let i;
	let j;
	let k;
	assert.strictEqual( battery.length, 20, 'battery size' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		N = tc.N;
		ldw = N + 2;
		H = new Float64Array( tc.H0 );
		Z = new Float64Array( N * N );
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				Z[ i + ( j * N ) ] = 1.0 / ( i + j + 2 );
			}
		}
		T = new Float64Array( ldw * ldw ).fill( 7.0 );
		V = new Float64Array( ldw * ldw ).fill( 7.0 );
		WV = new Float64Array( ldw * ldw ).fill( 7.0 );
		W = new Float64Array( 2000 );
		SR = new Float64Array( N );
		SI = new Float64Array( N );
		ns = new Int32Array( 1 );
		nd = new Int32Array( 1 );
		dlaqr2( tc.wantt === 1, tc.wantz === 1, N, tc.ktop - 1, tc.kbot - 1, tc.nw, H, 1, N, 0, tc.iloz - 1, tc.ihiz - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, ldw, 0, tc.nh, T, 1, ldw, 0, tc.nv, WV, 1, ldw, 0, W, 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( ns[ 0 ], tc.ns, tc.name + ': ns' );
		assert.strictEqual( nd[ 0 ], tc.nd, tc.name + ': nd' );
		assertArrayClose( Array.from( H ), tc.H, 1e-11, tc.name + ': H' );
		assertArrayClose( Array.from( Z ), tc.Z, 1e-11, tc.name + ': Z' );
		assertArrayClose( Array.from( SR ), tc.SR, 1e-11, tc.name + ': SR' );
		assertArrayClose( Array.from( SI ), tc.SI, 1e-11, tc.name + ': SI' );

		// The reference references T only in rows 1..JW (the JW-by-JW window, and JW-by-KLN in the horizontal slab update): rows JW+1..LDT keep their entry value.
		jw = Math.min( tc.nw, tc.kbot - tc.ktop + 1 );
		for ( j = 0; j < ldw; j++ ) {
			for ( i = jw; i < ldw; i++ ) {
				assert.strictEqual( T[ i + ( j * ldw ) ], 7.0, tc.name + ': T(' + ( i + 1 ) + ',' + ( j + 1 ) + ') untouched' );
			}
		}
	}
});

test( 'dlaqr2: windows with small graded subdiagonals, where dnrm2\'s reordered sum grows through DGEHRD (bit for bit in the exact mode; tickets 0133, 0169)', function t() {
	// `fixtures/battery_dnrm2.json`: battery_585, battery_2177 and battery_4335 from the LCG sweep, set up as in the battery above (here with leading dimension 30, as in the Fortran). Deflation, sorting and the window's Schur form are bit for bit in both modes; the first difference in the default mode is dnrm2 inside the spike reflector's DLARFG (one ulp: the shipped dnrm2 sums in four accumulators, ticket 0133), which the re-reduction of these ill-conditioned windows (DGEHRD) grows to about 1e-7 in H and Z. With the reference-order dnrm2 (`npm run test:exact`), every output matches the reference bit for bit.
	let diff;
	let ldw;
	let WV;
	let SR;
	let SI;
	let tc;
	let nd;
	let ns;
	let H;
	let Z;
	let T;
	let V;
	let W;
	let N;
	let i;
	let j;
	let k;
	assert.strictEqual( batteryDnrm2.length, 3, 'battery size' );
	for ( k = 0; k < batteryDnrm2.length; k++ ) {
		tc = batteryDnrm2[ k ];
		N = tc.N;
		ldw = 30;
		H = new Float64Array( tc.H0 );
		Z = new Float64Array( N * N );
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				Z[ i + ( j * N ) ] = 1.0 / ( i + j + 2 );
			}
		}
		T = new Float64Array( ldw * ldw ).fill( 7.0 );
		V = new Float64Array( ldw * ldw ).fill( 7.0 );
		WV = new Float64Array( ldw * ldw ).fill( 7.0 );
		W = new Float64Array( 2000 );
		SR = new Float64Array( N );
		SI = new Float64Array( N );
		ns = new Int32Array( 1 );
		nd = new Int32Array( 1 );
		dlaqr2( tc.wantt === 1, tc.wantz === 1, N, tc.ktop - 1, tc.kbot - 1, tc.nw, H, 1, N, 0, tc.iloz - 1, tc.ihiz - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, ldw, 0, tc.nh, T, 1, ldw, 0, tc.nv, WV, 1, ldw, 0, W, 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( ns[ 0 ], tc.ns, tc.name + ': ns' );
		assert.strictEqual( nd[ 0 ], tc.nd, tc.name + ': nd' );
		for ( i = 0; i < N; i++ ) {
			assert.ok( Object.is( SR[ i ], tc.SR[ i ] ), tc.name + ': SR[' + i + ']' );
			assert.ok( Object.is( SI[ i ], tc.SI[ i ] ), tc.name + ': SI[' + i + ']' );
		}
		for ( i = 0; i < N * N; i++ ) {
			if ( EXACT ) {
				assert.ok( Object.is( H[ i ], tc.H[ i ] ), tc.name + ': H[' + i + '] bit for bit: expected ' + tc.H[ i ] + ', got ' + H[ i ] );
				assert.ok( Object.is( Z[ i ], tc.Z[ i ] ), tc.name + ': Z[' + i + '] bit for bit: expected ' + tc.Z[ i ] + ', got ' + Z[ i ] );
			} else {
				// Default mode: the one-ulp dnrm2 difference, grown by the ill-conditioned re-reduction (largest seen: 1.0e-7 in H, 1.0e-8 in Z).
				diff = Math.max( Math.abs( H[ i ] - tc.H[ i ] ), Math.abs( Z[ i ] - tc.Z[ i ] ) );
				assert.ok( diff <= 5e-7, tc.name + ': H/Z[' + i + '] within 5e-7 of the reference: diff ' + diff );
			}
		}
	}
});

test( 'dlaqr2: a sorting swap whose recomputed magnitudes tie at rounding level keeps the reference block order (eigenvalue 3 vs pair -1 +- 2i)', function t() {
	// Window rows 3..8 (1-based): a 4x4 Hessenberg block with eigenvalues 3, -1 +- 2i, 2.25 (an orthogonal similarity of a quasi-triangular matrix) and a decoupled trailing 2x2 (H(7,6) = 0), so the trailing two deflate and the sort orders four undeflated eigenvalues whose |re|+|im| measures for 3 and -1 +- 2i agree to a few ulps. Expected SR/SI: the reference DLAQR2 (LAPACK 3.12.1, gfortran -O2 -ffp-contract=off) on the same input.
	const H = new Float64Array( [ 0.31468338603837576, 0.5, 0, 0, 0, 0, 0, 0, -0.11633085301906376, 0.12805900332893194, 1, 0, 0, 0, 0, 0, -0.17264669140458416, 0.28766894935987375, 1.8071897925361047, -1.198929135189268, 0, 0, 0, 0, 0.327057563153588, -0.14796810860185328, -0.6721868812272433, -1.1446383828605828, -2.196781774753637, 0, 0, 0, -0.1435360776463226, 0.09999872865155279, 1.1806096882448365, 1.7036484786493815, -0.4496656813659814, -0.352584363413448, 0, 0, -0.41085700174367845, -0.3213675533520838, 0.25895430505155326, -0.21838055498157916, 0.09446719764727829, 3.0371142716904593, 0, 0, -0.27362830600404564, -0.22446918847247455, -0.1364499938844005, -0.0015879559803698151, 0.3279515923131032, 0.20732312682425746, 0.1, 0.3, 0.129060990004363, 0.3463493431202831, -0.3150472151185606, 0.3112238379247597, -0.11758799367471973, 0.4797925352956134, 0.7, -0.2 ] ); // eslint-disable-line max-len
	const N = 8;
	const nw = 6;
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N );
	const SI = new Float64Array( N );
	const V = new Float64Array( nw * nw );
	const T = new Float64Array( nw * nw );
	const WV = new Float64Array( N * nw );
	const W = new Float64Array( N * N );
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const expSR = [ -9.99999999999999112E-01, -9.99999999999999112E-01, 2.99999999999999867E+00, 2.25, 4.32182538049647735E-01, -5.32182538049647658E-01 ];
	const expSI = [ 1.99999999999999933E+00, -1.99999999999999933E+00, 0.0, 0.0, 0.0, 0.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		Z[ i + ( i * N ) ] = 1.0;
	}
	dlaqr2( true, true, N, 0, N - 1, nw, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, nw, 0, nw, T, 1, nw, 0, N, WV, 1, N, 0, W, 1, 0 ); // eslint-disable-line max-len
	assert.equal( ns[ 0 ], 4, 'ns' );
	assert.equal( nd[ 0 ], 2, 'nd' );

	// The pair comes first and the real eigenvalue 3 third, as in the reference:
	assert.ok( SI[ 2 ] > 0.0 && SI[ 3 ] < 0.0, 'the complex pair occupies positions 3-4' );
	assert.equal( SI[ 4 ], 0.0, 'the real eigenvalue 3 is at position 5' );
	for ( i = 0; i < expSR.length; i++ ) {
		assert.ok( Math.abs( SR[ i + 2 ] - expSR[ i ] ) <= 1e-14, 'SR[' + ( i + 2 ) + ']: expected ' + expSR[ i ] + ', got ' + SR[ i + 2 ] );
		assert.ok( Math.abs( SI[ i + 2 ] - expSI[ i ] ) <= 1e-14, 'SI[' + ( i + 2 ) + ']: expected ' + expSI[ i ] + ', got ' + SI[ i + 2 ] );
	}
});


// AGGRESSIVE EARLY DEFLATION BY PROPERTY (shared implementation, DLAQR2 and DLAQR3 modes) //

/**
* Returns a random upper Hessenberg N-by-N column-major matrix with entries in [-0.5, 0.5) whose active block KTOP..KBOT is delimited by zero subdiagonals.
*
* @private
* @param {PositiveInteger} N - order
* @param {NonNegativeInteger} ktop - top of the active block (0-based)
* @param {NonNegativeInteger} kbot - bottom of the active block (0-based)
* @param {PositiveInteger} seed - LCG seed
* @param {Array} tiny - rows i (0-based) whose subdiagonal H(i,i-1) is set to 1e-18 (so that eigenvalues deflate)
* @returns {Float64Array} matrix
*/
function aedHess( N, ktop, kbot, seed, tiny ) {
	const H = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
			H[ i + ( j * N ) ] = ( seed / 2147483648 ) - 0.5;
		}
	}
	if ( ktop > 0 ) {
		H[ ktop + ( ( ktop - 1 ) * N ) ] = 0.0;
	}
	if ( kbot < N - 1 ) {
		H[ kbot + 1 + ( kbot * N ) ] = 0.0;
	}
	for ( i = 0; i < tiny.length; i++ ) {
		H[ tiny[ i ] + ( ( tiny[ i ] - 1 ) * N ) ] = 1e-18;
	}
	return H;
}

/**
* Runs `fcn` (dlaqr2 or dlaqr3) with WANTT, WANTZ, Z = I, ILOZ = 0, IHIZ = N-1, workspaces exactly JW-by-JW (NH = JW) and poisoned with NaN, and SR/SI poisoned with NaN; then checks the result by property.
*
* Checks: SR/SI written exactly at KWTOP..KBOT (0-based); Z orthogonal and Z * Hout * Z^T = Hin; Hout upper Hessenberg; the NS undeflated shifts SR/SI are the eigenvalues of the leading NS-by-NS block of the window (trace and trace of the square); the ND deflated eigenvalues are the diagonal (blocks) of the decoupled, quasi-triangular trailing part of the window.
*
* @private
* @param {Function} fcn - dlaqr2 or dlaqr3 (strided)
* @param {PositiveInteger} N - order
* @param {NonNegativeInteger} ktop - top of the active block (0-based)
* @param {NonNegativeInteger} kbot - bottom of the active block (0-based)
* @param {PositiveInteger} nw - deflation window size
* @param {PositiveInteger} seed - LCG seed
* @param {Array} tiny - rows i (0-based) whose subdiagonal H(i,i-1) is set to 1e-18 (so that eigenvalues deflate)
* @param {string} msg - message prefix
* @returns {Object} `ns`, `nd`
*/
function aedCheck( fcn, N, ktop, kbot, nw, seed, tiny, msg ) {
	const H0 = aedHess( N, ktop, kbot, seed, tiny );
	const jw = Math.min( nw, kbot - ktop + 1 );
	const kwtop = kbot - jw + 1;
	const H = new Float64Array( H0 );
	const Z = new Float64Array( N * N );
	const SR = new Float64Array( N ).fill( NaN );
	const SI = new Float64Array( N ).fill( NaN );
	const V = new Float64Array( jw * jw ).fill( NaN );
	const T = new Float64Array( jw * jw ).fill( NaN );
	const WV = new Float64Array( N * jw ).fill( NaN );
	const W = new Float64Array( ( 4 * N * N ) + 10000 ).fill( NaN );
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	let anorm;
	let maxr;
	let tr2;
	let tr;
	let d0;
	let r;
	let i;
	let j;
	let k;
	let l;
	for ( i = 0; i < N; i++ ) {
		Z[ i + ( i * N ) ] = 1.0;
	}
	fcn( true, true, N, ktop, kbot, nw, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SR, 1, 0, SI, 1, 0, V, 1, jw, 0, jw, T, 1, jw, 0, N, WV, 1, N, 0, W, 1, 0 ); // eslint-disable-line max-len
	assert.ok( ns[ 0 ] + nd[ 0 ] <= jw, msg + ': ns + nd <= jw' );

	// SR and SI are written at KWTOP..KBOT only:
	for ( i = 0; i < N; i++ ) {
		if ( i >= kwtop && i <= kbot ) {
			assert.ok( Number.isFinite( SR[ i ] ) && Number.isFinite( SI[ i ] ), msg + ': SR/SI[' + i + '] written' );
		} else {
			assert.ok( Number.isNaN( SR[ i ] ) && Number.isNaN( SI[ i ] ), msg + ': SR/SI[' + i + '] untouched' );
		}
	}

	// Z^T * Z = I and Z * Hout * Z^T = Hin:
	anorm = 1.0;
	for ( i = 0; i < N * N; i++ ) {
		anorm = Math.max( anorm, Math.abs( H0[ i ] ) );
	}
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			r = ( i === j ) ? -1.0 : 0.0;
			for ( k = 0; k < N; k++ ) {
				r += Z[ k + ( i * N ) ] * Z[ k + ( j * N ) ];
			}
			maxr = Math.max( maxr, Math.abs( r ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N, msg + ': Z orthogonal (residual ' + maxr + ')' );
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			r = -H0[ i + ( j * N ) ];
			for ( k = 0; k < N; k++ ) {
				tr = 0.0;
				for ( l = 0; l < N; l++ ) {
					tr += H[ k + ( l * N ) ] * Z[ j + ( l * N ) ];
				}
				r += Z[ i + ( k * N ) ] * tr;
			}
			maxr = Math.max( maxr, Math.abs( r ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N * anorm, msg + ': Z * H * Z^T = H0 (residual ' + maxr + ')' );

	// Hout is upper Hessenberg:
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			assert.strictEqual( H[ i + ( j * N ) ], 0.0, msg + ': H(' + i + ',' + j + ') = 0' );
		}
	}

	// The undeflated shifts are the eigenvalues of the leading NS-by-NS block of the window:
	if ( ns[ 0 ] > 0 ) {
		tr = 0.0;
		tr2 = 0.0;
		for ( i = kwtop; i < kwtop + ns[ 0 ]; i++ ) {
			tr -= SR[ i ];
			tr2 -= ( SR[ i ] * SR[ i ] ) - ( SI[ i ] * SI[ i ] );
			tr += H[ i + ( i * N ) ];
			for ( k = kwtop; k < kwtop + ns[ 0 ]; k++ ) {
				tr2 += H[ i + ( k * N ) ] * H[ k + ( i * N ) ];
			}
		}
		assert.ok( Math.abs( tr ) <= 1e-11 * N, msg + ': sum of the shifts = trace (residual ' + tr + ')' );
		assert.ok( Math.abs( tr2 ) <= 1e-11 * N, msg + ': sum of the squared shifts = trace of the square (residual ' + tr2 + ')' );
	}

	// The deflated eigenvalues are the decoupled quasi-triangular trailing part of the window:
	d0 = kbot - nd[ 0 ] + 1;
	if ( nd[ 0 ] > 0 && d0 > ktop ) {
		assert.strictEqual( H[ d0 + ( ( d0 - 1 ) * N ) ], 0.0, msg + ': deflated part decoupled' );
	}
	i = d0;
	while ( i <= kbot ) {
		if ( SI[ i ] === 0.0 ) {
			assert.strictEqual( SR[ i ], H[ i + ( i * N ) ], msg + ': deflated SR[' + i + '] = H(i,i)' );
			if ( i < kbot ) {
				assert.strictEqual( H[ i + 1 + ( i * N ) ], 0.0, msg + ': H(' + ( i + 1 ) + ',' + i + ') = 0' );
			}
			i += 1;
		} else {
			assert.ok( i < kbot && SI[ i ] > 0.0 && SI[ i + 1 ] === -SI[ i ] && SR[ i + 1 ] === SR[ i ], msg + ': deflated conjugate pair at ' + i );
			assert.ok( Math.abs( ( 2.0 * SR[ i ] ) - H[ i + ( i * N ) ] - H[ i + 1 + ( ( i + 1 ) * N ) ] ) <= 1e-13, msg + ': pair trace at ' + i );
			if ( i + 1 < kbot ) {
				assert.strictEqual( H[ i + 2 + ( ( i + 1 ) * N ) ], 0.0, msg + ': H(' + ( i + 2 ) + ',' + ( i + 1 ) + ') = 0' );
			}
			i += 2;
		}
	}
	return {
		'ns': ns[ 0 ],
		'nd': nd[ 0 ]
	};
}

test( 'dlaqr2: windows inside the active block, tight NaN-poisoned workspaces: SR/SI at KWTOP..KBOT, Z * H * Z^T = H0, undeflated shifts and deflated eigenvalues by property', function t() {
	let r;
	r = aedCheck( dlaqr2, 12, 1, 9, 5, 3, [], 'nw=5' );
	assert.strictEqual( r.ns, 5, 'nw=5: ns = jw' );
	r = aedCheck( dlaqr2, 12, 0, 10, 4, 17, [], 'nw=4' );
	assert.strictEqual( r.ns, 4, 'nw=4: ns = jw' );
	aedCheck( dlaqr2, 10, 2, 8, 7, 29, [], 'kwtop = ktop' );

	// Tiny subdiagonals in the window: some eigenvalues deflate and DGEHRD/DORMHR re-reduce the NS >= 3 undeflated ones:
	r = aedCheck( dlaqr2, 12, 1, 10, 6, 3, [ 10, 8 ], 'partial nw=6' );
	assert.ok( r.ns >= 3 && r.nd > 0, 'partial nw=6: ns >= 3, nd > 0' );
	r = aedCheck( dlaqr2, 16, 1, 14, 10, 9, [ 14, 12 ], 'partial nw=10' );
	assert.ok( r.ns >= 3 && r.nd > 0, 'partial nw=10: ns >= 3, nd > 0' );
});

test( 'dlaqr3 (shared implementation): small windows (DLAHQR) and a window wider than NMIN = 75 (DLAQR4), checked by property', function t() {
	let r;
	r = aedCheck( dlaqr3, 12, 1, 9, 5, 3, [], 'dlaqr3 nw=5' );
	assert.strictEqual( r.ns, 5, 'dlaqr3 nw=5: ns = jw' );
	aedCheck( dlaqr3, 10, 2, 8, 7, 29, [], 'dlaqr3 kwtop = ktop' );
	r = aedCheck( dlaqr3, 12, 1, 10, 6, 3, [ 10, 8 ], 'dlaqr3 partial nw=6' );
	assert.ok( r.ns >= 3 && r.nd > 0, 'dlaqr3 partial nw=6: ns >= 3, nd > 0' );
	r = aedCheck( dlaqr3, 90, 2, 87, 80, 41, [], 'dlaqr3 nw=80' );
	assert.ok( r.ns > 2, 'dlaqr3 nw=80: ns > 2' );

	// DLAQR4's Schur vectors expose deflatable eigenvalues in this window (corrupted Schur vectors leave ND = 0):
	assert.ok( r.nd > 0, 'dlaqr3 nw=80: nd > 0' );
});
