/* eslint-disable no-restricted-syntax, max-len, max-params, max-lines, max-statements, max-lines-per-function */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dgges from './../lib/strided.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dgges.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) { return JSON.parse( line ); } );


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( t ) { return t.name === name; } );
}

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

function noop() { return false; }

// A diagonal pencil (diag(2s,3s), I) is its own generalized Schur form, so S
// must come back as diag(2s,3s) up to sign and order, at the input's scale.
function assertSchurScale( S, s ) {
	const d = [ Math.abs( S[ 0 ] ) / s, Math.abs( S[ 3 ] ) / s ].sort();
	assertClose( d[ 0 ], 2, 1e-14, 'S(1,1)/s' );
	assertClose( d[ 1 ], 3, 1e-14, 'S(2,2)/s' );
	assert.equal( S[ 1 ], 0, 'S(2,1)' );
}

function selectAll() { return true; }

function selectPositiveReal( alphar, alphai, beta ) { // eslint-disable-line no-unused-vars
	if ( beta === 0.0 ) { return false; }
	return ( alphar / beta ) > 0.0;
}

function selectLargeBeta( alphar, alphai, beta ) { // eslint-disable-line no-unused-vars
	return Math.abs( beta ) > 0.5;
}

function runFixture( tc, jobvslStr, jobvsrStr, sortStr, sel ) {
	const sdim = new Int32Array( 1 );
	const tol = 1e-9;

	const n = tc.n;
	const A = new Float64Array( tc.Ain );
	const B = new Float64Array( tc.Bin );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( Math.max( 1, n * n ) );
	const VSR = new Float64Array( Math.max( 1, n * n ) );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16, 1 ) );
	const BWORK = new Uint8Array( Math.max( 1, n ) );

	const result = dgges( jobvslStr, jobvsrStr, sortStr, sel, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );

	assert.equal( result, tc.info, 'info' );
	assertArrayClose( A, tc.S, tol, 'S' );
	assertArrayClose( B, tc.T, tol, 'T' );
	assertArrayClose( ALPHAR, tc.alphar, tol, 'alphar' );
	assertArrayClose( ALPHAI, tc.alphai, tol, 'alphai' );
	assertArrayClose( BETA, tc.beta, tol, 'beta' );
}


// TESTS //

test( 'dgges: main export is a function', function t() {
	assert.strictEqual( typeof dgges, 'function', 'is a function' );
});

test( 'dgges: throws TypeError for invalid jobvsl', function t() {
	assert.throws( function throws() {
		const sdim = new Int32Array( 1 );
		dgges( 'invalid', 'compute-vectors', 'none', noop, 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, sdim, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0, new Uint8Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dgges: throws TypeError for invalid jobvsr', function t() {
	assert.throws( function throws() {
		const sdim = new Int32Array( 1 );
		dgges( 'compute-vectors', 'invalid', 'none', noop, 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, sdim, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0, new Uint8Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dgges: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const sdim = new Int32Array( 1 );
		dgges( 'compute-vectors', 'compute-vectors', 'none', noop, -1, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, sdim, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0, new Uint8Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dgges: N=0 quick return', function t() {
	const sdim = new Int32Array( 1 );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, sdim, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Uint8Array( 1 ), 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 0, 'sdim' );
});

test( 'dgges: 2x2 diagonal jobvsl=N jobvsr=N (fixture)', function t() {
	runFixture( findCase( '2x2_diag_no_vectors' ), 'no-vectors', 'no-vectors', 'none', noop );
});

test( 'dgges: 2x2 both vectors (fixture)', function t() {
	runFixture( findCase( '2x2_both_vectors' ), 'compute-vectors', 'compute-vectors', 'none', noop );
});

test( 'dgges: 3x3 right-only (fixture)', function t() {
	runFixture( findCase( '3x3_right_only' ), 'no-vectors', 'compute-vectors', 'none', noop );
});

test( 'dgges: 3x3 left-only (fixture)', function t() {
	runFixture( findCase( '3x3_left_only' ), 'compute-vectors', 'no-vectors', 'none', noop );
});

test( 'dgges: 4x4 complex eigs (fixture)', function t() {
	runFixture( findCase( '4x4_complex_eigs' ), 'compute-vectors', 'compute-vectors', 'none', noop );
});

test( 'dgges: 1x1 trivial (fixture)', function t() {
	runFixture( findCase( '1x1_trivial' ), 'compute-vectors', 'compute-vectors', 'none', noop );
});

test( 'dgges: 4x4 general (fixture)', function t() {
	runFixture( findCase( '4x4_general' ), 'compute-vectors', 'compute-vectors', 'none', noop );
});

test( 'dgges: sort=sort, selectAll triggers complex pair logic', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 0, 1, -1, 0 ] ); // pure rotation -> complex eigs
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: sort=sort, none selected', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 1, 0, 0, 2 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 0, 'sdim' );
});

test( 'dgges: sort=sort, partial selection by positive real eigvals', function t() {
	const sdim = new Int32Array( 1 );
	const n = 3;
	const A = new Float64Array( [ -1, 0, 0, 0, 2, 0, 0, 0, 3 ] );
	const B = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectPositiveReal, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );

	// Eigenvalues: -1, 2, 3 → 2 selected (positive real)
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: sort=sort, beta selection', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 1, 0, 0, 2 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectLargeBeta, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: jobvsl=V jobvsr=N (left-only)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 2, 0, 0, 3 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( 1 );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'no-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, 1, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
});

test( 'dgges: jobvsl=N jobvsr=V (right-only)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 2, 0, 0, 3 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( 1 );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'no-vectors', 'compute-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, 1, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
});

test( 'dgges: tiny-norm matrix triggers A-scaling (ilascl)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;
	const A = new Float64Array( [ 2 * s, 0, 0, 3 * s ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );

	// The Schur form S is returned at the input's scale (the scaling is undone):
	assertSchurScale( A, s );
});

test( 'dgges: huge-norm matrix triggers A-scaling (down)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e200;
	const A = new Float64Array( [ 2 * s, 0, 0, 3 * s ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );

	// The Schur form S is returned at the input's scale (the scaling is undone):
	assertSchurScale( A, s );
});

test( 'dgges: tiny-norm B triggers B-scaling (ilbscl)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;
	const A = new Float64Array( [ 1, 0, 0, 2 ] );
	const B = new Float64Array( [ s, 0, 0, s ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
});

test( 'dgges: huge-norm B triggers B-scaling (down)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e200;
	const A = new Float64Array( [ 1, 0, 0, 2 ] );
	const B = new Float64Array( [ s, 0, 0, s ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
});

test( 'dgges: 4x4 with sort=sort and complex pairs (selectAll)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 4;

	// Block-diagonal with 2 complex-pair 2x2 blocks
	const A = new Float64Array( [ 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, -2, 0 ] );
	const B = new Float64Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 4, 'all selected (sdim=4)' );
});

test( 'dgges: sort=sort with tiny-norm A (ilascl + wantst)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;
	const A = new Float64Array( [ 2 * s, 0, 0, 3 * s ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: sort=sort with tiny-norm B (ilbscl + wantst)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;
	const A = new Float64Array( [ 1, 0, 0, 2 ] );
	const B = new Float64Array( [ s, 0, 0, s ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: scaled A with complex eigenvalue pair (ilascl + complex)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;

	// rotation: complex conjugate pair
	const A = new Float64Array( [ 0, s, -s, 0 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: scaled B with complex eigenvalue pair (ilbscl + complex)', function t() {
	const sdim = new Int32Array( 1 );
	const n = 2;
	const s = 1e-200;
	const A = new Float64Array( [ 0, 1, -1, 0 ] );
	const B = new Float64Array( [ s, 0, 0, s ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectAll, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim' );
});

test( 'dgges: 3x3 with sort=sort and only first selected', function t() {
	const sdim = new Int32Array( 1 );
	const n = 3;
	const A = new Float64Array( [ 5, 0, 0, 0, 1, 0, 0, 0, 0.1 ] );
	const B = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( n );
	const ALPHAI = new Float64Array( n );
	const BETA = new Float64Array( n );
	const VSL = new Float64Array( n * n );
	const VSR = new Float64Array( n * n );
	const WORK = new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) );
	const BWORK = new Uint8Array( n );
	function selectBig( ar, ai, b ) { // eslint-disable-line no-unused-vars
		return Math.abs( ar ) > 3.0;
	}
	const result = dgges( 'compute-vectors', 'compute-vectors', 'sort', selectBig, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VSL, 1, n, 0, VSR, 1, n, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( result, 0, 'info' );
	assert.equal( sdim[ 0 ], 1, 'one selected' );
});

test( 'dgges: when dhgeqz fails it returns its INFO at once: A and ALPHAR are left scaled, SELCTG is never called and SDIM stays 0 (ticket 0083)', async function t() {
	// DGGES sets INFO and jumps to the end (GO TO 50), past the sort, the back-permutation, the unscaling and the SDIM recount. No input found makes DHGEQZ fail (a NaN converges), so the failing callee is substituted. A tiny A (norm 3e-160 < SMLNUM) is scaled up to ANRMTO before the QZ step; the reference returns it that way.
	const base = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dhgeqz/lib/base.js': function failingDhgeqz() {
			return 1;
		}
	}).then( function getDefault( m ) {
		return m.default;
	});
	const sdim = new Int32Array( 1 );
	const n = 2;
	const A = new Float64Array( [ 3e-160, 0, 0, 1e-160 ] );
	const B = new Float64Array( [ 1, 0, 0, 1 ] );
	const ALPHAR = new Float64Array( [ 7, 7 ] );
	let calls = 0;
	const res = base( 'compute-vectors', 'compute-vectors', 'sort', function selectAll() {
		calls += 1;
		return true;
	}, n, A, 1, n, 0, B, 1, n, 0, sdim, ALPHAR, 1, 0, new Float64Array( n ), 1, 0, new Float64Array( n ), 1, 0, new Float64Array( n * n ), 1, n, 0, new Float64Array( n * n ), 1, n, 0, new Float64Array( Math.max( 8 * n, ( 6 * n ) + 16 ) ), 1, 0, new Uint8Array( n ), 1, 0 );
	assert.equal( res, 1, 'info' );
	assert.equal( sdim[ 0 ], 0, 'sdim' );
	assert.equal( calls, 0, 'selctg calls' );
	assert.ok( Math.abs( A[ 0 ] ) > 1e-150, 'A(0,0) left scaled up to about ANRMTO (6.7e-139), not 3e-160: ' + A[ 0 ] );
	assert.deepStrictEqual( Array.from( ALPHAR ), [ 7, 7 ], 'ALPHAR not touched by an unscaling' );
});

/**
* Returns N*N deterministic pseudo-random values in [-0.5, 0.5) (column-major), with rows 1 and 2 zero except their diagonal entries and column 3 zero except its diagonal entry, so that balancing with `'permute'` isolates three eigenvalues away from the ends.
*
* @private
* @param {integer} seed - seed
* @param {integer} N - order
* @returns {Array} values
*/
function permutableMat( seed, N ) {
	const out = [];
	let x = seed;
	let i;
	let j;
	for ( i = 0; i < N * N; i++ ) {
		x = ( ( x * 1103515245 ) + 12345 ) % 2147483648;
		out.push( ( x / 2147483648 ) - 0.5 );
	}
	for ( j = 0; j < N; j++ ) {
		if ( j !== 1 ) {
			out[ 1 + ( j * N ) ] = 0.0;
		}
		if ( j !== 2 ) {
			out[ 2 + ( j * N ) ] = 0.0;
		}
	}
	for ( i = 0; i < N; i++ ) {
		if ( i !== 3 ) {
			out[ i + ( 3 * N ) ] = 0.0;
		}
	}
	return out;
}

/**
* Returns `X * Y * W^T` for N-by-N column-major arrays.
*
* @private
* @param {Collection} X - left factor
* @param {Collection} Y - middle factor
* @param {Collection} W - right factor (transposed)
* @param {integer} N - order
* @returns {Array} product
*/
function xywt( X, Y, W, N ) {
	const XY = new Array( N * N ).fill( 0.0 );
	const M = new Array( N * N ).fill( 0.0 );
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		for ( k = 0; k < N; k++ ) {
			for ( i = 0; i < N; i++ ) {
				XY[ i + ( j * N ) ] += X[ i + ( k * N ) ] * Y[ k + ( j * N ) ];
			}
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( k = 0; k < N; k++ ) {
			for ( i = 0; i < N; i++ ) {
				M[ i + ( j * N ) ] += XY[ i + ( k * N ) ] * W[ j + ( k * N ) ];
			}
		}
	}
	return M;
}

/**
* Returns the largest absolute elementwise difference `X - Y`.
*
* @private
* @param {Collection} X - first array
* @param {Collection} Y - second array
* @returns {number} max difference
*/
function maxDiff( X, Y ) {
	let out = 0.0;
	let i;
	for ( i = 0; i < X.length; i++ ) {
		out = Math.max( out, Math.abs( X[ i ] - Y[ i ] ) );
	}
	return out;
}

test( 'dgges: a pencil that balancing permutes (two isolated rows, one isolated column; ilo = 1, ihi = 3) has Schur vectors back-permuted: A = VSL*S*VSR^T, B = VSL*T*VSR^T', function t() {
	const N = 6;
	const A0 = permutableMat( 3, N );
	const B0 = permutableMat( 5, N );
	const sdim = new Int32Array( 1 );
	const A = new Float64Array( A0 );
	const B = new Float64Array( B0 );
	const VSL = new Float64Array( N * N );
	const VSR = new Float64Array( N * N );
	const I = new Array( N * N ).fill( 0.0 );
	const tol = 1e-13 * N;
	const anrm = maxDiff( A0, I );
	const bnrm = maxDiff( B0, I );
	let i;
	let j;
	for ( i = 0; i < N; i++ ) {
		I[ i + ( i * N ) ] = 1.0;
	}
	const info = dgges( 'compute-vectors', 'compute-vectors', 'none', noop, N, A, 1, N, 0, B, 1, N, 0, sdim, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, VSL, 1, N, 0, VSR, 1, N, 0, new Float64Array( Math.max( 8 * N, ( 6 * N ) + 16 ) ), 1, 0, new Uint8Array( N ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( sdim[ 0 ], 0, 'sdim' );
	assert.ok( maxDiff( xywt( VSL, A, VSR, N ), A0 ) <= tol * anrm, 'A = VSL*S*VSR^T' );
	assert.ok( maxDiff( xywt( VSL, B, VSR, N ), B0 ) <= tol * bnrm, 'B = VSL*T*VSR^T' );
	assert.ok( maxDiff( xywt( I, VSL, VSL, N ), I ) <= tol, 'VSL*VSL^T = I' );
	assert.ok( maxDiff( xywt( I, VSR, VSR, N ), I ) <= tol, 'VSR*VSR^T = I' );
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 1; i < N; i++ ) {
			assert.equal( B[ i + ( j * N ) ], 0.0, 'T upper triangular' );
			if ( i > j + 1 ) {
				assert.equal( A[ i + ( j * N ) ], 0.0, 'S upper quasi-triangular' );
			}
		}
	}
});
