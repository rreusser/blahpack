/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import { format } from '../../../util.js';
import dtgsna from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'dtgsna.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, format( '%s[%d]', msg, i ) );
	}
}

function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

/**
* Builds an N x N column-major Float64Array from a list of (i,j,value) triplets (1-based).
*/
function buildMat( N, ld, triplets ) {
	const a = new Float64Array( ld * N );
	let i, t;
	for ( i = 0; i < triplets.length; i++ ) {
		t = triplets[ i ];

		// 1-based i,j
		a[ ( t[ 1 ] - 1 ) * ld + ( t[ 0 ] - 1 ) ] = t[ 2 ];
	}
	return a;
}

function runCase( name, job, howmny, N, A, B, VL, VR, SELECT ) {
	const ld = Math.max( N, 1 );
	const s = new Float64Array( Math.max( N, 1 ) );
	const DIF = new Float64Array( Math.max( N, 1 ) );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( Math.max( 500, 1 ) );
	const IWORK = new Int32Array( Math.max( 500, 1 ) );
	const sel = SELECT || new Uint8Array( Math.max( N, 1 ) );

	const info = dtgsna( job, howmny, sel, 1, 0, N,
		A, 1, ld, 0,
		B, 1, ld, 0,
		VL, 1, ld, 0,
		VR, 1, ld, 0,
		s, 1, 0,
		DIF, 1, 0,
		N, M, WORK, 1, 0, IWORK, 1, 0 );

	const tc = findCase( name );
	assert.equal( info, tc.info, name + ':info' );
	assert.equal( M[ 0 ], tc.M, name + ':M' );
	if ( tc.S ) {
		assertArrayClose( s.slice( 0, tc.S.length ), tc.S, 1e-10, name + ':S' );
	}
	if ( tc.DIF ) {
		assertArrayClose( DIF.slice( 0, tc.DIF.length ), tc.DIF, 1e-10, name + ':DIF' );
	}
}


// TESTS //

test( 'dtgsna: main export is a function', function t() {
	assert.strictEqual( typeof dtgsna, 'function', 'is a function' );
});

test( 'dtgsna: n1_both_all (N=1, both, all)', function t() {
	const A = buildMat( 1, 1, [ [ 1, 1, 3.0 ] ] );
	const B = buildMat( 1, 1, [ [ 1, 1, 2.0 ] ] );
	const VL = buildMat( 1, 1, [ [ 1, 1, 1.0 ] ] );
	const VR = buildMat( 1, 1, [ [ 1, 1, 1.0 ] ] );
	runCase( 'n1_both_all', 'both', 'all', 1, A, B, VL, VR, null );
});

test( 'dtgsna: n3_eig_all (N=3, eigenvalues, all)', function t() {
	const A = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.5 ], [ 1, 3, 0.3 ], [ 2, 2, 2 ], [ 2, 3, 0.4 ], [ 3, 3, 3 ] ] );
	const B = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.2 ], [ 1, 3, 0.1 ], [ 2, 2, 1.5 ], [ 2, 3, 0.3 ], [ 3, 3, 2 ] ] );
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	runCase( 'n3_eig_all', 'eigenvalues', 'all', 3, A, B, VL, VR, null );
});

test( 'dtgsna: n3_vec_all (N=3, eigenvectors, all)', function t() {
	const A = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.5 ], [ 1, 3, 0.3 ], [ 2, 2, 2 ], [ 2, 3, 0.4 ], [ 3, 3, 3 ] ] );
	const B = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.2 ], [ 1, 3, 0.1 ], [ 2, 2, 1.5 ], [ 2, 3, 0.3 ], [ 3, 3, 2 ] ] );
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	runCase( 'n3_vec_all', 'eigenvectors', 'all', 3, A, B, VL, VR, null );
});

test( 'dtgsna: n3_both_all', function t() {
	const A = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.5 ], [ 1, 3, 0.3 ], [ 2, 2, 2 ], [ 2, 3, 0.4 ], [ 3, 3, 3 ] ] );
	const B = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.2 ], [ 1, 3, 0.1 ], [ 2, 2, 1.5 ], [ 2, 3, 0.3 ], [ 3, 3, 2 ] ] );
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	runCase( 'n3_both_all', 'both', 'all', 3, A, B, VL, VR, null );
});

test( 'dtgsna: n3_both_selected (selected=1,3)', function t() {
	const A = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.5 ], [ 1, 3, 0.3 ], [ 2, 2, 2 ], [ 2, 3, 0.4 ], [ 3, 3, 3 ] ] );
	const B = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 1, 2, 0.2 ], [ 1, 3, 0.1 ], [ 2, 2, 1.5 ], [ 2, 3, 0.3 ], [ 3, 3, 2 ] ] );
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const SEL = new Uint8Array( 3 );
	SEL[ 0 ] = 1;
	SEL[ 2 ] = 1;
	runCase( 'n3_both_selected', 'both', 'selected', 3, A, B, VL, VR, SEL );
});

test( 'dtgsna: n0 (N=0 quick return)', function t() {
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	runCase( 'n0', 'both', 'all', 0, A, B, VL, VR, null );
});

test( 'dtgsna: n2_diag_both (N=2, both, all)', function t() {
	const A = buildMat( 2, 2, [ [ 1, 1, 2 ], [ 2, 2, 5 ] ] );
	const B = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	runCase( 'n2_diag_both', 'both', 'all', 2, A, B, VL, VR, null );
});

test( 'dtgsna: throws TypeError for invalid job', function t() {
	assert.throws( function throws() {
		dtgsna( 'bogus', 'all', new Uint8Array( 1 ), 1, 0, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 0,
			new Float64Array( 1 ), 1, 0,
			0, new Int32Array( 1 ), new Float64Array( 1 ), 1, 0, 1,
			new Int32Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'dtgsna: throws TypeError for invalid howmny', function t() {
	assert.throws( function throws() {
		dtgsna( 'both', 'bogus', new Uint8Array( 1 ), 1, 0, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 0,
			new Float64Array( 1 ), 1, 0,
			0, new Int32Array( 1 ), new Float64Array( 1 ), 1, 0, 1,
			new Int32Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'dtgsna: lwork=-1 query mode returns 0 and lwmin', function t() {
	const A = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const B = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const s = new Float64Array( 2 );
	const DIF = new Float64Array( 2 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 50 );
	const IWORK = new Int32Array( 10 );
	const sel = new Uint8Array( 2 );
	const info = dtgsna( 'both', 'all', sel, 1, 0, 2,
		A, 1, 2, 0, B, 1, 2, 0, VL, 1, 2, 0, VR, 1, 2, 0,
		s, 1, 0, DIF, 1, 0, 2, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.ok( WORK[ 0 ] > 0, 'lwmin written to WORK[0]' );
});

test( 'dtgsna: insufficient WORK throws RangeError', function t() {
	const A = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const B = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const s = new Float64Array( 2 );
	const DIF = new Float64Array( 2 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 1 ); // lwmin for N=2, both = 2*2*4+16 = 32
	const IWORK = new Int32Array( 10 );
	const sel = new Uint8Array( 2 );

	// Caller owns WORK; an undersized workspace is a loud RangeError.
	assert.throws( function throws() {
		dtgsna( 'both', 'all', sel, 1, 0, 2,
			A, 1, 2, 0, B, 1, 2, 0, VL, 1, 2, 0, VR, 1, 2, 0,
			s, 1, 0, DIF, 1, 0, 2, M, WORK, 1, 0, IWORK, 1, 0 );
	}, RangeError );
});

test( 'dtgsna: insufficient mm returns -15 (selected, mm<m)', function t() {
	const A = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const B = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 2 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const s = new Float64Array( 2 );
	const DIF = new Float64Array( 2 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 100 );
	const IWORK = new Int32Array( 10 );
	const sel = new Uint8Array( [ 1, 1 ] );

	// mm=1 < m=2 selected
	const info = dtgsna( 'both', 'selected', sel, 1, 0, 2,
		A, 1, 2, 0, B, 1, 2, 0, VL, 1, 2, 0, VR, 1, 2, 0,
		s, 1, 0, DIF, 1, 0, 1, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, -15, 'info' );
});

test( 'dtgsna: complex eigenvalue pair (2x2 block), eigenvalues path', function t() {
	// A is a 2x2 real-Schur block with complex eigenvalues; B identity-like
	// Eigenvalues of (A,B) with complex pair: A[0,1]=1, A[1,0]=-1 produces ±i
	const A = buildMat( 2, 2, [ [ 1, 1, 0 ], [ 1, 2, 1 ], [ 2, 1, -1 ], [ 2, 2, 0 ] ] );
	const B = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const s = new Float64Array( 2 );
	const DIF = new Float64Array( 2 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 200 );
	const IWORK = new Int32Array( 30 );
	const sel = new Uint8Array( 2 );
	const info = dtgsna( 'eigenvalues', 'all', sel, 1, 0, 2,
		A, 1, 2, 0, B, 1, 2, 0, VL, 1, 2, 0, VR, 1, 2, 0,
		s, 1, 0, DIF, 1, 0, 2, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 2, 'M' );

	// s[0] and s[1] should be equal for the complex pair, finite, positive
	assert.ok( isFinite( s[ 0 ] ) && s[ 0 ] > 0, 's[0] valid' );
	assert.equal( s[ 0 ], s[ 1 ], 's[0] == s[1] for complex pair' );
});

test( 'dtgsna: complex eigenvalue pair, eigenvectors path with dtgsyl', function t() {
	// A 3x3 with a 2x2 complex block at top, 1x1 real at bottom
	const A = buildMat( 3, 3, [
		[ 1, 1, 0 ], [ 1, 2, 1 ], [ 1, 3, 0.1 ],
		[ 2, 1, -1 ], [ 2, 2, 0 ], [ 2, 3, 0.2 ],
		[ 3, 3, 2 ]
	]);
	const B = buildMat( 3, 3, [
		[ 1, 1, 1 ], [ 1, 3, 0.05 ],
		[ 2, 2, 1 ], [ 2, 3, 0.1 ],
		[ 3, 3, 1.5 ]
	]);
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const s = new Float64Array( 3 );
	const DIF = new Float64Array( 3 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 500 );
	const IWORK = new Int32Array( 60 );
	const sel = new Uint8Array( 3 );
	const info = dtgsna( 'eigenvectors', 'all', sel, 1, 0, 3,
		A, 1, 3, 0, B, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0,
		s, 1, 0, DIF, 1, 0, 3, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 3, 'M' );

	// All DIF values should be finite, non-negative
	assert.ok( isFinite( DIF[ 0 ] ) && DIF[ 0 ] >= 0, 'DIF[0] valid' );
	assert.equal( DIF[ 0 ], DIF[ 1 ], 'DIF[0]==DIF[1] for complex pair' );
	assert.ok( isFinite( DIF[ 2 ] ) && DIF[ 2 ] >= 0, 'DIF[2] valid' );
});

test( 'dtgsna: complex pair selected (somcon + pair both selected)', function t() {
	// Tests SELECT[k] || SELECT[k+1] branch in complex pair path
	const A = buildMat( 3, 3, [
		[ 1, 1, 0 ], [ 1, 2, 1 ], [ 1, 3, 0.1 ],
		[ 2, 1, -1 ], [ 2, 2, 0 ], [ 2, 3, 0.2 ],
		[ 3, 3, 2 ]
	]);
	const B = buildMat( 3, 3, [
		[ 1, 1, 1 ], [ 1, 3, 0.05 ],
		[ 2, 2, 1 ], [ 2, 3, 0.1 ],
		[ 3, 3, 1.5 ]
	]);
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const s = new Float64Array( 3 );
	const DIF = new Float64Array( 3 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 500 );
	const IWORK = new Int32Array( 60 );
	const sel = new Uint8Array( [ 1, 0, 0 ] ); // first of pair selected
	const info = dtgsna( 'both', 'selected', sel, 1, 0, 3,
		A, 1, 3, 0, B, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0,
		s, 1, 0, DIF, 1, 0, 3, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 2, 'pair counts as 2' );
});

test( 'dtgsna: complex pair NOT selected (skip path, somcon + pair)', function t() {
	// Tests "if (!SELECT[k] && !SELECT[k+1]) continue" in pair path
	const A = buildMat( 3, 3, [
		[ 1, 1, 0 ], [ 1, 2, 1 ], [ 1, 3, 0.1 ],
		[ 2, 1, -1 ], [ 2, 2, 0 ], [ 2, 3, 0.2 ],
		[ 3, 3, 2 ]
	]);
	const B = buildMat( 3, 3, [
		[ 1, 1, 1 ], [ 1, 3, 0.05 ],
		[ 2, 2, 1 ], [ 2, 3, 0.1 ],
		[ 3, 3, 1.5 ]
	]);
	const VL = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const VR = buildMat( 3, 3, [ [ 1, 1, 1 ], [ 2, 2, 1 ], [ 3, 3, 1 ] ] );
	const s = new Float64Array( 3 );
	const DIF = new Float64Array( 3 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 500 );
	const IWORK = new Int32Array( 60 );
	const sel = new Uint8Array( [ 0, 0, 1 ] ); // skip pair, only third
	const info = dtgsna( 'both', 'selected', sel, 1, 0, 3,
		A, 1, 3, 0, B, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0,
		s, 1, 0, DIF, 1, 0, 3, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 1, 'only the real eigenvalue is counted' );
});

test( 'dtgsna: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dtgsna( 'both', 'all', new Uint8Array( 1 ), 1, 0, -1,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 1, 0,
			new Float64Array( 1 ), 1, 0,
			new Float64Array( 1 ), 1, 0,
			0, new Int32Array( 1 ), new Float64Array( 1 ), 1, 0, 1,
			new Int32Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'dtgsna: 2x2 block with B(1,1) = 0 is perturbed by DLAG2 using SAFMIN = SMLNUM*EPS (ticket 0089)', function t() {
	// Reference: SMLNUM = DLAMCH('S')/EPS, and DLAG2 receives SAFMIN = SMLNUM*EPS = 2^-1022. DLAG2 replaces a B diagonal below BMIN = SQRT(SAFMIN)*MAX(|B|) by SIGN(BMIN, B11), so B(1,1) = 0 becomes ~1.49e-154 and the pencil A = [0 1; -1e-154 0], B = diag(0, 1) has a finite complex pair.
	// Expected DIF from the reference Fortran (DTGSNA JOB='V', HOWMNY='A', LAPACK 3.12.0, gfortran): DIF(1) = DIF(2) = 2.31584178474632374. With SAFMIN = 0, DLAG2 does not perturb B(1,1), divides by zero and DIF is NaN.
	const A = buildMat( 2, 2, [ [ 1, 2, 1.0 ], [ 2, 1, -1e-154 ] ] );
	const B = buildMat( 2, 2, [ [ 2, 2, 1.0 ] ] );
	const VL = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const VR = buildMat( 2, 2, [ [ 1, 1, 1 ], [ 2, 2, 1 ] ] );
	const s = new Float64Array( 2 );
	const DIF = new Float64Array( 2 );
	const M = new Int32Array( 1 );
	const WORK = new Float64Array( 200 );
	const IWORK = new Int32Array( 30 );
	const sel = new Uint8Array( 2 );
	const info = dtgsna( 'eigenvectors', 'all', sel, 1, 0, 2,
		A, 1, 2, 0, B, 1, 2, 0, VL, 1, 2, 0, VR, 1, 2, 0,
		s, 1, 0, DIF, 1, 0, 2, M, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( M[ 0 ], 2, 'M' );
	assertArrayClose( DIF, [ 2.31584178474632374, 2.31584178474632374 ], 1e-14, 'DIF' );
});

test( 'dtgsna: pair_vec_all (2x2 block, eigenvectors: DIF of the pair is bounded by COND; ticket 0058)', function t() {
	const A = buildMat( 3, 3, [
		[ 1, 1, 1 ], [ 1, 2, 1 ], [ 1, 3, 0.1 ],
		[ 2, 1, -1e-4 ], [ 2, 2, 1 ], [ 2, 3, 0.2 ],
		[ 3, 3, 2 ]
	]);
	const B = buildMat( 3, 3, [
		[ 1, 1, 1 ], [ 1, 3, 0.05 ],
		[ 2, 2, 1 ], [ 2, 3, 0.1 ],
		[ 3, 3, 1.5 ]
	]);
	runCase( 'pair_vec_all', 'eigenvectors', 'all', 3, A, B, new Float64Array( 9 ), new Float64Array( 9 ), null );
});
