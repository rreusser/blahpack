/* eslint-disable max-len, max-statements, max-lines, max-statements-per-line, no-mixed-operators, no-restricted-syntax, camelcase, require-jsdoc */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT, assertReference, fromHex } from '../../../../test/harness/exact.js';
import zgeevx from './../lib/strided.js';
import zgehrd from './../../zgehrd/lib/base.js';
import { importWithDependencies } from './../../../../test/harness/constants.js';


// FIXTURES //

const EPS = 2.220446049250313e-16; // double-precision machine epsilon
const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zgeevx.jsonl' );
const lines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) { return JSON.parse( line ); } );

// Upper triangular test input (Schur form is deterministic, so both RCONDE and RCONDV can be compared exactly against Fortran).
const A3_TRIU = [
	1.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	2.0,
	0.0,
	3.0,
	0.0,
	0.0,
	0.0,
	0.0,
	1.0,
	1.0,
	0.0,
	5.0,
	0.0
];


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( t ) { return t.name === name; } );
}

function assertEigenvaluesClose( actual, expected, tol, msg ) {
	const N = expected.length / 2;
	const a = [];
	const e = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		a.push( [ actual[ 2 * i ], actual[ 2 * i + 1 ] ] );
		e.push( [ expected[ 2 * i ], expected[ 2 * i + 1 ] ] );
	}
	a.sort( function cmp( x, y ) { return x[ 0 ] - y[ 0 ] || x[ 1 ] - y[ 1 ]; } );
	e.sort( function cmp( x, y ) { return x[ 0 ] - y[ 0 ] || x[ 1 ] - y[ 1 ]; } );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( a[ i ][ 0 ] - e[ i ][ 0 ] ) < tol && Math.abs( a[ i ][ 1 ] - e[ i ][ 1 ] ) < tol, msg + ': eigenvalue ' + i );
	}
}

function assertRightEigenvectors( A_orig, N, wv, vrv, tol, msg ) {
	let av_re, av_im, vr_re, vr_im, err, are, aim, vre, vim, lr, li, sr, si, i;
	let j, k;
	for ( j = 0; j < N; j++ ) {
		lr = wv[ 2 * j ];
		li = wv[ 2 * j + 1 ];
		for ( i = 0; i < N; i++ ) {
			av_re = 0.0;
			av_im = 0.0;
			for ( k = 0; k < N; k++ ) {
				are = A_orig[ 2 * ( i + k * N ) ];
				aim = A_orig[ 2 * ( i + k * N ) + 1 ];
				vre = vrv[ 2 * ( k + j * N ) ];
				vim = vrv[ 2 * ( k + j * N ) + 1 ];
				av_re += are * vre - aim * vim;
				av_im += are * vim + aim * vre;
			}
			vr_re = vrv[ 2 * ( i + j * N ) ];
			vr_im = vrv[ 2 * ( i + j * N ) + 1 ];
			sr = lr * vr_re - li * vr_im;
			si = lr * vr_im + li * vr_re;
			err = Math.abs( av_re - sr ) + Math.abs( av_im - si );
			assert.ok( err < tol, msg + ': A*v != lambda*v at (' + i + ',' + j + '), err=' + err );
		}
	}
}

function assertLeftEigenvectors( A_orig, N, wv, vlv, tol, msg ) {
	// u(j)^H A = lambda(j) u(j)^H
	let ua_re, ua_im, ul_re, ul_im, err, ure, uim, are, aim, lr, li, sr, si, i;
	let j, k;
	for ( j = 0; j < N; j++ ) {
		lr = wv[ 2 * j ];
		li = wv[ 2 * j + 1 ];
		for ( i = 0; i < N; i++ ) {
			ua_re = 0.0;
			ua_im = 0.0;
			for ( k = 0; k < N; k++ ) {
				ure = vlv[ 2 * ( k + j * N ) ];
				uim = -vlv[ 2 * ( k + j * N ) + 1 ];
				are = A_orig[ 2 * ( k + i * N ) ];
				aim = A_orig[ 2 * ( k + i * N ) + 1 ];
				ua_re += ure * are - uim * aim;
				ua_im += ure * aim + uim * are;
			}
			ul_re = vlv[ 2 * ( i + j * N ) ];
			ul_im = -vlv[ 2 * ( i + j * N ) + 1 ];
			sr = lr * ul_re - li * ul_im;
			si = lr * ul_im + li * ul_re;
			err = Math.abs( ua_re - sr ) + Math.abs( ua_im - si );
			assert.ok( err < tol, msg + ': u^H A != lambda u^H at (' + i + ',' + j + '), err=' + err );
		}
	}
}

function assertRelClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length >= expected.length, true, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) <= tol * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), msg + '[' + i + ']: ' + actual[ i ] + ' expected ' + expected[ i ] );
	}
}

function makeComplex128Array( data ) {
	return new Complex128Array( new Float64Array( data ).buffer );
}

/**
* Calls zgeevx with fresh outputs and returns them.
*
* @private
* @param {string} balanc - balancing option
* @param {string} jobvl - left eigenvector option
* @param {string} jobvr - right eigenvector option
* @param {string} sense - condition number option
* @param {NonNegativeInteger} N - order of A
* @param {Array<number>} aData - interleaved column-major A
* @param {PositiveInteger} [lworkIn] - WORK length (default `N*N + 2*N`, the minimum; ztrevc3 back-transforms blocked only with more)
* @returns {Object} outputs
*/
function callZgeevx( balanc, jobvl, jobvr, sense, N, aData, lworkIn ) {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const abnrm = new Float64Array( 1 );
	const RCONDE = new Float64Array( Math.max( N, 1 ) );
	const RCONDV = new Float64Array( Math.max( N, 1 ) );
	const SCALE = new Float64Array( Math.max( N, 1 ) );
	const RWORK = new Float64Array( Math.max( 2 * N, 1 ) );
	const lwork = lworkIn || Math.max( 1, ( N * N ) + ( 2 * N ) );
	const WORK = new Complex128Array( lwork );
	const VL = new Complex128Array( Math.max( N * N, 1 ) );
	const VR = new Complex128Array( Math.max( N * N, 1 ) );
	const ld = Math.max( N, 1 );
	const A = makeComplex128Array( aData );
	const w = new Complex128Array( Math.max( N, 1 ) );
	ilo[ 0 ] = -99; // sentinels: every path must write ilo and ihi
	ihi[ 0 ] = -99;
	abnrm[ 0 ] = 0;
	const res = zgeevx( balanc, jobvl, jobvr, sense, N, A, 1, ld, 0, w, 1, 0, VL, 1, ld, 0, VR, 1, ld, 0, ilo, ihi, SCALE, 1, 0, abnrm, RCONDE, 1, 0, RCONDV, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
	return {
		'info': res,
		'ilo': ilo[ 0 ],
		'ihi': ihi[ 0 ],
		'abnrm': abnrm[ 0 ],
		'A': reinterpret( A, 0 ),
		'w': reinterpret( w, 0 ),
		'VL': reinterpret( VL, 0 ),
		'VR': reinterpret( VR, 0 ),
		'SCALE': SCALE,
		'RCONDE': RCONDE,
		'RCONDV': RCONDV
	};
}


// TESTS //

test( 'zgeevx: n0 (N=0 quick return)', function t() {
	const res = callZgeevx( 'none', 'no-vectors', 'no-vectors', 'none', 0, [ 0, 0 ] );
	const tc = findCase( 'n0' );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.ilo, 0, 'ilo' );
	assert.equal( res.ihi, -1, 'ihi' );
});

test( 'zgeevx: N=1 balance=none, no vectors', function t() {
	const res = callZgeevx( 'none', 'no-vectors', 'no-vectors', 'none', 1, [ 3.0, 2.0 ] );
	const tc = findCase( 'n1_none' );
	assert.equal( res.info, 0 );
	assert.equal( res.ilo, tc.ilo - 1 );
	assert.equal( res.ihi, tc.ihi - 1 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) < 1e-12, 'abnrm' );
	assertEigenvaluesClose( res.w, tc.w, 1e-14, 'eigenvalues' );
});

test( 'zgeevx: N=2 balance=both, right eigenvectors (diagonal)', function t() {
	const A_data = [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0 ];
	const res = callZgeevx( 'both', 'no-vectors', 'compute-vectors', 'none', 2, A_data );
	const tc = findCase( 'n2_balanceB_vr' );
	assert.equal( res.info, 0 );
	assert.equal( res.ilo, tc.ilo - 1 );
	assert.equal( res.ihi, tc.ihi - 1 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) < 1e-12, 'abnrm' );
	assertEigenvaluesClose( res.w, tc.w, 1e-14, 'eigenvalues' );
	assertRightEigenvectors( A_data, 2, res.w, res.VR, 1e-12, 'eigenvec' );
});

test( 'zgeevx: N=2 balance=none, both eigenvectors', function t() {
	const A_data = [ 1.0, 2.0, 0.0, 1.0, 3.0, 0.0, 4.0, -1.0 ];
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'none', 2, A_data );
	const tc = findCase( 'n2_none_both' );
	assert.equal( res.info, 0 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) < 1e-10, 'abnrm' );
	assertEigenvaluesClose( res.w, tc.w, 1e-12, 'eigenvalues' );
	assertRightEigenvectors( A_data, 2, res.w, res.VR, 1e-10, 'right' );
	assertLeftEigenvectors( A_data, 2, res.w, res.VL, 1e-10, 'left' );
});

test( 'zgeevx: N=3 balance=scale, right eigenvectors', function t() {
	const A_data = [
		1.0,
		0.0,
		0.0,
		-1.0,
		0.0,
		0.0,
		2.0,
		1.0,
		3.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.5,
		5.0,
		-2.0
	];
	const res = callZgeevx( 'scale', 'no-vectors', 'compute-vectors', 'none', 3, A_data );
	const tc = findCase( 'n3_scale_vr' );
	assert.equal( res.info, 0 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) < 1e-10, 'abnrm' );
	assertEigenvaluesClose( res.w, tc.w, 1e-12, 'eigenvalues' );
	assertRightEigenvectors( A_data, 3, res.w, res.VR, 1e-10, 'right' );
});

test( 'zgeevx: N=4 balance=permute, both eigenvectors', function t() {
	const A_data = [
		10.0,
		0.0,
		0.5,
		-0.5,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.5,
		20.0,
		0.0,
		0.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0,
		30.0,
		0.0,
		0.5,
		-0.5,
		0.0,
		0.0,
		0.0,
		0.0,
		0.5,
		0.5,
		40.0,
		0.0
	];
	const res = callZgeevx( 'permute', 'compute-vectors', 'compute-vectors', 'none', 4, A_data );
	const tc = findCase( 'n4_permute_both' );
	assert.equal( res.info, 0 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) < 1e-10, 'abnrm' );
	assertEigenvaluesClose( res.w, tc.w, 1e-10, 'eigenvalues' );
	assertRightEigenvectors( A_data, 4, res.w, res.VR, 1e-8, 'right' );
	assertLeftEigenvectors( A_data, 4, res.w, res.VL, 1e-8, 'left' );
});

function sortByEig( w, vals ) {
	const out = [];
	let i;
	for ( i = 0; i < vals.length; i++ ) {
		out.push( [ w[ 2 * i ], w[ 2 * i + 1 ], vals[ i ] ] );
	}
	out.sort( function cmp( a, b ) { return a[ 0 ] - b[ 0 ] || a[ 1 ] - b[ 1 ]; } );
	return out;
}

test( 'zgeevx: N=3 triu sense=eigenvalues — RCONDE matches Fortran exactly', function t() {
	let i;
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'eigenvalues', 3, A3_TRIU.slice() );
	const tc = findCase( 'n3_triu_sense_b' );
	const actual = sortByEig( res.w, res.RCONDE );
	const exp = sortByEig( tc.w, tc.rconde );
	assert.equal( res.info, 0 );
	for ( i = 0; i < 3; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 2 ] - exp[ i ][ 2 ] ) < 1e-13, 'RCONDE[' + i + ']=' + actual[ i ][ 2 ] + ' exp ' + exp[ i ][ 2 ] );
	}
});

test( 'zgeevx: N=3 triu sense=right-vectors — RCONDV matches Fortran exactly', function t() {
	let i;
	const res = callZgeevx( 'none', 'no-vectors', 'compute-vectors', 'right-vectors', 3, A3_TRIU.slice() );
	const tc = findCase( 'n3_triu_sense_b' );
	const actual = sortByEig( res.w, res.RCONDV );
	const exp = sortByEig( tc.w, tc.rcondv );
	assert.equal( res.info, 0 );
	for ( i = 0; i < 3; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 2 ] - exp[ i ][ 2 ] ) < 1e-13, 'RCONDV[' + i + ']=' + actual[ i ][ 2 ] + ' exp ' + exp[ i ][ 2 ] );
	}
});

test( 'zgeevx: N=3 triu sense=both — RCONDE and RCONDV match Fortran exactly', function t() {
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'both', 3, A3_TRIU.slice() );
	const tc = findCase( 'n3_triu_sense_b' );
	const ar = sortByEig( res.w, res.RCONDE );
	const av = sortByEig( res.w, res.RCONDV );
	const er = sortByEig( tc.w, tc.rconde );
	const ev = sortByEig( tc.w, tc.rcondv );
	let i;
	assert.equal( res.info, 0 );
	for ( i = 0; i < 3; i++ ) {
		assert.ok( Math.abs( ar[ i ][ 2 ] - er[ i ][ 2 ] ) < 1e-13, 'RCONDE' );
		assert.ok( Math.abs( av[ i ][ 2 ] - ev[ i ][ 2 ] ) < 1e-13, 'RCONDV' );
	}
});

test( 'zgeevx: N=3 sense=both with balance=both — every output matches the reference (bit for bit in the exact mode; ticket 0061)', function t() {
	// The Schur form, VL, VR, W, SCALE and RCONDV match the reference bit for bit in both modes. RCONDE(3) is one ulp
	// off in the default mode: ZTRSNA's DZNRM2 of the unnormalized right eigenvector, whose four-accumulator sum keeps
	// its own order (CONVENTIONS X8, ticket 0133). With the reference-order dznrm2 (npm run test:exact) it matches too.
	const aData = [
		1.0,
		0.5,
		0.0,
		1.0,
		0.5,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		0.0,
		0.5,
		0.5,
		-1.0,
		1.0,
		0.0,
		5.0,
		-1.0
	];
	const res = callZgeevx( 'both', 'compute-vectors', 'compute-vectors', 'both', 3, aData, 400 ); // the Fortran program's LWORK: ztrevc3 back-transforms blocked, as there
	const tc = findCase( 'n3_sense_b_bits' );
	const outputs = {
		'w': res.w,
		't1': res.A.slice( 0, 6 ),
		't2': res.A.slice( 6, 12 ),
		't3': res.A.slice( 12, 18 ),
		'vl1': res.VL.slice( 0, 6 ),
		'vl2': res.VL.slice( 6, 12 ),
		'vl3': res.VL.slice( 12, 18 ),
		'vr1': res.VR.slice( 0, 6 ),
		'vr2': res.VR.slice( 6, 12 ),
		'vr3': res.VR.slice( 12, 18 ),
		'scale': res.SCALE,
		'rconde': res.RCONDE,
		'rcondv': res.RCONDV
	};
	let expected;
	let key;
	let i;
	assert.equal( res.info, tc.info );
	for ( key in outputs ) {
		if ( EXACT ) {
			assertReference( outputs[ key ], tc[ key ], key );
			continue;
		}
		expected = tc[ key ].map( fromHex );
		for ( i = 0; i < expected.length; i++ ) {
			assert.ok( Math.abs( outputs[ key ][ i ] - expected[ i ] ) <= 4.0 * EPS * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), key + '[' + i + ']: ' + outputs[ key ][ i ] + ' expected ' + expected[ i ] );
		}
	}
});

// The n3_sense_e, n3_sense_v and n3_sense_b input (column-major, interleaved re/im):
const A3_SENSE = [
	1.0,
	0.5,
	0.0,
	1.0,
	0.5,
	0.0,
	2.0,
	0.0,
	3.0,
	0.0,
	0.0,
	0.5,
	0.5,
	-1.0,
	1.0,
	0.0,
	5.0,
	-1.0
];

function assertSenseCase( res, tc ) {
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.ilo, tc.ilo - 1, 'ilo' );
	assert.equal( res.ihi, tc.ihi - 1, 'ihi' );
	assertRelClose( [ res.abnrm ], [ tc.abnrm ], 1e-14, 'abnrm' );
	assertRelClose( res.w, tc.w, 1e-14, 'w' );
	if ( tc.rconde ) {
		assertRelClose( res.RCONDE, tc.rconde, 1e-14, 'rconde' );
	}
	if ( tc.rcondv ) {
		assertRelClose( res.RCONDV, tc.rcondv, 1e-14, 'rcondv' );
	}
}

test( 'zgeevx: n3_sense_e (sense=eigenvalues, both eigenvectors, balance=none)', function t() {
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'eigenvalues', 3, A3_SENSE.slice(), 400 ); // the Fortran program's LWORK
	assertSenseCase( res, findCase( 'n3_sense_e' ) );
});

test( 'zgeevx: n3_sense_v (sense=right-vectors, right eigenvectors, balance=none)', function t() {
	const res = callZgeevx( 'none', 'no-vectors', 'compute-vectors', 'right-vectors', 3, A3_SENSE.slice(), 400 );
	assertSenseCase( res, findCase( 'n3_sense_v' ) );
});

test( 'zgeevx: n3_sense_b (sense=both, both eigenvectors, balance=both)', function t() {
	const res = callZgeevx( 'both', 'compute-vectors', 'compute-vectors', 'both', 3, A3_SENSE.slice(), 400 );
	assertSenseCase( res, findCase( 'n3_sense_b' ) );
});

test( 'zgeevx: N=1 sense=both matches the reference (RCONDV = |A(1,1)|, not 1; regression: an invented N=1 shortcut; ticket 0110)', function t() {
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'both', 1, [ 3.0, 2.0 ] );
	const tc = findCase( 'n1_sense_b' );
	assert.equal( res.info, tc.info );
	assert.equal( res.ilo, tc.ilo - 1 );
	assert.equal( res.ihi, tc.ihi - 1 );
	assert.ok( Math.abs( res.abnrm - tc.abnrm ) <= 1e-15 * tc.abnrm, 'abnrm' );
	assert.deepEqual( Array.from( res.w ), tc.w, 'w' );
	assert.equal( res.RCONDE[ 0 ], tc.rconde[ 0 ], 'RCONDE' );
	assert.ok( Math.abs( res.RCONDV[ 0 ] - tc.rcondv[ 0 ] ) <= 1e-15 * tc.rcondv[ 0 ], 'RCONDV' );
});

test( 'zgeevx: eigenvalues-only path with sense=right-vectors uses schur mode', function t() {
	// Triggers the `else` branch where neither vl nor vr is computed but sense != 'none' forces zhseqr to produce the Schur form.
	let i;
	const res = callZgeevx( 'none', 'no-vectors', 'no-vectors', 'right-vectors', 3, A3_TRIU.slice() );
	const tc = findCase( 'n3_triu_sense_b' );
	const actual = sortByEig( res.w, res.RCONDV );
	const exp = sortByEig( tc.w, tc.rcondv );
	assert.equal( res.info, 0 );
	for ( i = 0; i < 3; i++ ) {
		assert.ok( Math.abs( actual[ i ][ 2 ] - exp[ i ][ 2 ] ) < 1e-13, 'RCONDV[' + i + ']' );
	}
});

function scaledTriuA3( S ) {
	return [
		1.0 * S,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		2.0 * S,
		0.0,
		3.0 * S,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0 * S,
		1.0 * S,
		0.0,
		5.0 * S,
		0.0
	];
}

test( 'zgeevx: tiny-scale matrix triggers anrm<SMLNUM scaling path', function t() {
	let i;
	const S = 1e-200;
	const aData = scaledTriuA3( S );
	const res = callZgeevx( 'none', 'compute-vectors', 'compute-vectors', 'both', 3, aData );
	assert.equal( res.info, 0 );
	const sorted = [];
	for ( i = 0; i < 3; i++ ) {
		sorted.push( res.w[ 2 * i ] );
	}
	sorted.sort( function cmp( a, b ) { return a - b; } );
	assert.ok( Math.abs( sorted[ 0 ] - ( 1 * S ) ) < ( 1e-12 * S ), 'eig0' );
	assert.ok( Math.abs( sorted[ 1 ] - ( 3 * S ) ) < ( 1e-12 * S ), 'eig1' );
	assert.ok( Math.abs( sorted[ 2 ] - ( 5 * S ) ) < ( 1e-12 * S ), 'eig2' );
	for ( i = 0; i < 3; i++ ) {
		assert.ok( res.RCONDV[ i ] > 0 && Number.isFinite( res.RCONDV[ i ] ), 'rcondv finite' );
	}
});

test( 'zgeevx: huge-scale matrix triggers anrm>BIGNUM scaling path', function t() {
	let i;
	const S = 1e200;
	const aData = scaledTriuA3( S );
	const res = callZgeevx( 'none', 'no-vectors', 'no-vectors', 'none', 3, aData );
	assert.equal( res.info, 0 );
	const sorted = [];
	for ( i = 0; i < 3; i++ ) {
		sorted.push( res.w[ 2 * i ] );
	}
	sorted.sort( function cmp( a, b ) { return a - b; } );
	assert.ok( Math.abs( sorted[ 0 ] - ( 1 * S ) ) < ( 1e-12 * S ), 'eig0' );
	assert.ok( Math.abs( sorted[ 2 ] - ( 5 * S ) ) < ( 1e-12 * S ), 'eig2' );
});

test( 'zgeevx: the reference minimum WORK suffices past the blocking threshold (ticket 0100)', function t() {
	let seed = 7;
	let opt, i, r;
	function rnd() {
		seed = ( seed * 16807 ) % 2147483647;
		return ( seed / 2147483647 ) - 0.5;
	}
	function run( jobv, sense, N, Av0, lwork ) {
		const A = new Complex128Array( Av0 );
		const W = new Complex128Array( N );
		const VL = new Complex128Array( N * N );
		const VR = new Complex128Array( N * N );
		const RCONDE = new Float64Array( N );
		const RCONDV = new Float64Array( N );
		const SCALE = new Float64Array( N );
		const abnrm = new Float64Array( 1 );
		const info = zgeevx( 'both', jobv, jobv, sense, N, A, 1, N, 0, W, 1, 0, VL, 1, N, 0, VR, 1, N, 0, new Int32Array( 1 ), new Int32Array( 1 ), SCALE, 1, 0, abnrm, RCONDE, 1, 0, RCONDV, 1, 0, new Complex128Array( lwork ), 1, 0, new Float64Array( 2 * N ), 1, 0 );
		return [ info, Array.from( reinterpret( W, 0 ) ), Array.from( RCONDE ), Array.from( RCONDV ) ];
	}
	function close( got, want, rtol, msg ) {
		let k;
		for ( k = 0; k < want.length; k++ ) {
			assert.ok( Math.abs( got[ k ] - want[ k ] ) <= rtol * ( ( want[ k ] === 0.0 ) ? 1.0 : Math.abs( want[ k ] ) ), msg + '[' + k + ']: ' + got[ k ] + ' vs ' + want[ k ] );
		}
	}
	const N = 40; // > NB+1 so the optimum blocks zgehrd; <= NMIN so zhseqr does not adapt to the length
	const Av0 = new Float64Array( 2 * N * N );
	for ( i = 0; i < Av0.length; i++ ) {
		Av0[ i ] = rnd();
	}
	opt = run( 'compute-vectors', 'both', N, Av0, 200 * N );
	r = run( 'compute-vectors', 'none', N, Av0, 2 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	close( r[ 1 ], opt[ 1 ], 1e-12, 'w' );
	r = run( 'compute-vectors', 'eigenvalues', N, Av0, 2 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	close( r[ 1 ], opt[ 1 ], 1e-12, 'w' );
	close( r[ 2 ], opt[ 2 ], 1e-10, 'RCONDE' );
	r = run( 'compute-vectors', 'both', N, Av0, ( N * N ) + ( 2 * N ) );
	assert.equal( r[ 0 ], 0, 'info' );
	close( r[ 1 ], opt[ 1 ], 1e-12, 'w' );
	close( r[ 2 ], opt[ 2 ], 1e-10, 'RCONDE' );
	for ( i = 0; i < N; i++ ) {
		// RCONDV is ZLACN2's estimate on the Schur form, whose phases the Hessenberg blocking can change:
		assert.ok( r[ 3 ][ i ] <= 2.0 * opt[ 3 ][ i ] && opt[ 3 ][ i ] <= 2.0 * r[ 3 ][ i ], 'RCONDV[' + i + ']' );
	}
	r = run( 'no-vectors', 'none', N, Av0, 2 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	close( r[ 1 ], opt[ 1 ], 1e-12, 'w' );

	// One below the reference minimums throws:
	assert.throws( function throws() {
		run( 'compute-vectors', 'none', N, Av0, ( 2 * N ) - 1 );
	}, /WORK array must have at least 80 elements/ );
	assert.throws( function throws() {
		run( 'compute-vectors', 'both', N, Av0, ( N * N ) + ( 2 * N ) - 1 );
	}, /WORK array must have at least 1680 elements/ );
	assert.throws( function throws() {
		run( 'no-vectors', 'right-vectors', N, Av0, ( N * N ) + ( 2 * N ) - 1 );
	}, /WORK array must have at least 1680 elements/ );
});

test( 'zgeevx: TMP = CONJG( V(K,I) ) / SQRT( ... ) divides by ( d, +0 ), as the reference does (largest entry negative real)', function t() {
	const tc = findCase( 'signed_zeros_normalize' );
	const res = callZgeevx( 'both', 'compute-vectors', 'compute-vectors', 'none', 2, [ 1.0, 0.0, 0.0, 0.0, -3.0, 0.0, 2.0, 0.0 ] );
	assert.equal( res.info, tc.info, 'info' );
	assertReference( res.w, tc.w, 'w' );
	assertReference( res.VL.subarray( 0, 4 ), tc.vl1, 'vl1' );
	assertReference( res.VL.subarray( 4, 8 ), tc.vl2, 'vl2' );
	assertReference( res.VR.subarray( 0, 4 ), tc.vr1, 'vr1' );
	assertReference( res.VR.subarray( 4, 8 ), tc.vr2, 'vr2' );
});

test( 'zgeevx: after a QR failure on a scaled matrix, eigenvalues isolated by balancing (below ilo) are unscaled', async function t() {
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../zgehrd/lib/base.js': function nanZgehrd( n, ilo, ihi, H, sh1, sh2, oH, ...rest ) {
			const out = zgehrd( n, ilo, ihi, H, sh1, sh2, oH, ...rest );
			// A NaN in the active block of H (rows ilo..ihi) keeps zhseqr from converging there:
			reinterpret( H, 0 )[ 2 * ( oH + ( ilo * sh1 ) + ( ilo * sh2 ) ) ] = NaN;
			return out;
		}
	});
	const N = 4;
	const scales = [ 1e-300, 1e300 ];
	const cases = [ [ 'permute', 'no-vectors' ], [ 'both', 'compute-vectors' ] ];
	// Column-major; column 0 is zero below the diagonal, so zgebal isolates the eigenvalue (3+i)*scale (reference ILO = 2):
	const vals = [
		3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		1.0, 0.5, 1.0, -1.0, 4.0, 0.0, 1.0, 2.0,
		2.0, 0.0, 2.0, 1.0, -1.0, 0.5, 3.0, 0.0,
		-1.0, 1.0, 0.5, 0.0, 1.0, -2.0, 2.0, 1.0
	];
	let info;
	let msg;
	let ilo;
	let ihi;
	let wv;
	let w;
	let A;
	let i;
	let s;
	let k;
	for ( k = 0; k < scales.length; k++ ) {
		for ( s = 0; s < cases.length; s++ ) {
			msg = cases[ s ].join( '/' ) + ', scale ' + scales[ k ];
			A = new Complex128Array( vals.length / 2 );
			wv = reinterpret( A, 0 );
			for ( i = 0; i < vals.length; i++ ) {
				wv[ i ] = vals[ i ] * scales[ k ];
			}
			w = new Complex128Array( N );
			ilo = new Int32Array( [ -99 ] );
			ihi = new Int32Array( [ -99 ] );
			info = mod.default( cases[ s ][ 0 ], cases[ s ][ 1 ], cases[ s ][ 1 ], 'none', N, A, 1, N, 0, w, 1, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, ilo, ihi, new Float64Array( N ), 1, 0, new Float64Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Complex128Array( 500 ), 1, 0, new Float64Array( 2 * N ), 1, 0 );
			wv = reinterpret( w, 0 );
			assert.ok( info > 0, msg + ': info > 0 (got ' + info + ')' );
			assert.equal( ilo[ 0 ], 1, msg + ': ilo' );
			assert.equal( ihi[ 0 ], 3, msg + ': ihi' );
			assert.ok( Math.abs( wv[ 0 ] - ( 3.0 * scales[ k ] ) ) <= 1e-14 * 3.0 * scales[ k ], msg + ': re(w[0]) unscaled (got ' + wv[ 0 ] + ')' );
			assert.ok( Math.abs( wv[ 1 ] - scales[ k ] ) <= 1e-14 * 3.0 * scales[ k ], msg + ': im(w[0]) unscaled (got ' + wv[ 1 ] + ')' );
		}
	}
});
