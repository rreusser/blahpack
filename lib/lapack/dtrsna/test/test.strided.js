/* eslint-disable no-restricted-syntax, max-len, max-statements, vars-on-top, require-jsdoc */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dtrsna from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dtrsna.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
} );


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( tc ) {
		return tc.name === name;
	} );
}

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function packCM( N, rows ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			out[ ( j * N ) + i ] = rows[ i ][ j ];
		}
	}
	return out;
}

function selFromBools( arr ) {
	const s = new Uint8Array( arr.length );
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		s[ i ] = ( arr[ i ] ) ? 1 : 0;
	}
	return s;
}

function runCM( job, howmny, N, T, VL, VR, SELECT, mm, s, SEP ) {
	const m = new Int32Array( 1 );
	const ld = Math.max( N, 1 );
	const lw = Math.max( N, 1 );
	const WORK = new Float64Array( lw * Math.max( N + 6, 1 ) );
	const IWORK = new Int32Array( Math.max( 2 * N, 1 ) );
	return {
		'info': dtrsna( job, howmny, SELECT, 1, 0, N, T, 1, ld, 0, VL, 1, ld, 0, VR, 1, ld, 0, s, 1, 0, SEP, 1, 0, mm, m, WORK, 1, lw, 0, IWORK, 1, 0 ),
		'm': m[ 0 ]
	};
}

const EYE3 = [ [ 1.0, 0.0, 0.0 ], [ 0.0, 1.0, 0.0 ], [ 0.0, 0.0, 1.0 ] ];
const DIAG3 = [ [ 1.0, 0.0, 0.0 ], [ 0.0, 2.0, 0.0 ], [ 0.0, 0.0, 4.0 ] ];


// TESTS //

test( 'dtrsna: main export is a function', function t() {
	assert.strictEqual( typeof dtrsna, 'function', 'is a function' );
} );

test( 'dtrsna: n1_both job=both howmny=all', function t() {
	const tc = findCase( 'n1_both' );
	const T = new Float64Array( [ 5.0 ] );
	const VL = new Float64Array( [ 1.0 ] );
	const VR = new Float64Array( [ 1.0 ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'all', 1, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO, 'info' );
	assert.equal( res.m, tc.M, 'm' );
	assertClose( s[ 0 ], tc.S1, 1e-13, 'S1' );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-13, 'SEP1' );
} );

test( 'dtrsna: n1 job=eigenvalues howmny=all (skip wantsp branch)', function t() {
	const T = new Float64Array( [ 5.0 ] );
	const VL = new Float64Array( [ 1.0 ] );
	const VR = new Float64Array( [ 1.0 ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'eigenvalues', 'all', 1, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, 0, 'info' );
	assertClose( s[ 0 ], 1.0, 1e-13, 'S' );
} );

test( 'dtrsna: n1 job=eigenvectors howmny=all (skip wants branch)', function t() {
	const T = new Float64Array( [ 5.0 ] );
	const VL = new Float64Array( [ 1.0 ] );
	const VR = new Float64Array( [ 1.0 ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'eigenvectors', 'all', 1, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, 0, 'info' );
	assertClose( SEP[ 0 ], 5.0, 1e-13, 'SEP' );
} );

test( 'dtrsna: n1 howmny=selected, SELECT[0]=0 (early exit)', function t() {
	const T = new Float64Array( [ 5.0 ] );
	const VL = new Float64Array( [ 1.0 ] );
	const VR = new Float64Array( [ 1.0 ] );
	const SELECT = new Uint8Array( [ 0 ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'selected', 1, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, 0, 'info' );
	assert.equal( res.m, 0, 'm=0' );
} );

test( 'dtrsna: n0 quick return', function t() {
	const m = new Int32Array( 1 );
	const T = new Float64Array( 0 );
	const VL = new Float64Array( 0 );
	const VR = new Float64Array( 0 );
	const SELECT = new Uint8Array( 0 );
	const s = new Float64Array( 1 );
	const SEP = new Float64Array( 1 );
	const WORK = new Float64Array( 0 );
	const IWORK = new Int32Array( 0 );
	const res = dtrsna( 'both', 'all', SELECT, 1, 0, 0, T, 1, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, s, 1, 0, SEP, 1, 0, 1, m, WORK, 1, 1, 0, IWORK, 1, 0 );
	assert.equal( res, 0, 'info' );
	assert.equal( m[ 0 ], 0, 'm' );
} );

test( 'dtrsna: n3_diag_job_E_all', function t() {
	const tc = findCase( 'n3_diag_job_E_all' );
	const T = packCM( 3, DIAG3 );
	const VL = packCM( 3, EYE3 );
	const VR = packCM( 3, EYE3 );
	const SELECT = selFromBools( [ true, true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'eigenvalues', 'all', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assert.equal( res.m, tc.M );
	assertClose( s[ 0 ], tc.S1, 1e-13, 'S1' );
	assertClose( s[ 1 ], tc.S2, 1e-13, 'S2' );
	assertClose( s[ 2 ], tc.S3, 1e-13, 'S3' );
} );

test( 'dtrsna: n3_diag_job_V_all', function t() {
	const tc = findCase( 'n3_diag_job_V_all' );
	const T = packCM( 3, DIAG3 );
	const VL = packCM( 3, EYE3 );
	const VR = packCM( 3, EYE3 );
	const SELECT = selFromBools( [ true, true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'eigenvectors', 'all', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-12, 'SEP1' );
	assertClose( SEP[ 1 ], tc.SEP2, 1e-12, 'SEP2' );
	assertClose( SEP[ 2 ], tc.SEP3, 1e-12, 'SEP3' );
} );

test( 'dtrsna: n3_diag_job_B_all', function t() {
	const tc = findCase( 'n3_diag_job_B_all' );
	const T = packCM( 3, DIAG3 );
	const VL = packCM( 3, EYE3 );
	const VR = packCM( 3, EYE3 );
	const SELECT = selFromBools( [ true, true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'all', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assert.equal( res.m, tc.M );
	assertClose( s[ 0 ], tc.S1, 1e-13, 'S1' );
	assertClose( s[ 1 ], tc.S2, 1e-13, 'S2' );
	assertClose( s[ 2 ], tc.S3, 1e-13, 'S3' );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-12, 'SEP1' );
	assertClose( SEP[ 1 ], tc.SEP2, 1e-12, 'SEP2' );
	assertClose( SEP[ 2 ], tc.SEP3, 1e-12, 'SEP3' );
} );

test( 'dtrsna: n3_triangular_job_B (column-major)', function t() {
	const tc = findCase( 'n3_triangular_job_B' );
	const T = packCM( 3, [
		[ 1.0, 0.5, 0.25 ],
		[ 0.0, 2.0, 0.5 ],
		[ 0.0, 0.0, 4.0 ]
	] );
	const VL = packCM( 3, [
		[ 1.0, 0.0, 0.0 ],
		[ 0.0, 0.9701425001453319, 0.0 ],
		[ 0.0, -0.24253562503633297, 1.0 ]
	] );
	const VR = packCM( 3, [
		[ 1.0, 0.4472135954999579, 0.12038585308576454 ],
		[ 0.0, 0.8944271909999159, 0.24077170617152908 ],
		[ 0.0, 0.0, 0.9630868246861164 ]
	] );
	const SELECT = selFromBools( [ true, true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'all', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assertClose( s[ 0 ], tc.S1, 1e-12, 'S1' );
	assertClose( s[ 1 ], tc.S2, 1e-12, 'S2' );
	assertClose( s[ 2 ], tc.S3, 1e-12, 'S3' );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-10, 'SEP1' );
	assertClose( SEP[ 1 ], tc.SEP2, 1e-10, 'SEP2' );
	assertClose( SEP[ 2 ], tc.SEP3, 1e-10, 'SEP3' );
} );

test( 'dtrsna: n3_diag_selected_k2 howmny=selected', function t() {
	const tc = findCase( 'n3_diag_selected_k2' );
	const T = packCM( 3, DIAG3 );
	const VL = packCM( 3, [
		[ 0.0, 0.0, 0.0 ],
		[ 1.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0 ]
	] );
	const VR = packCM( 3, [
		[ 0.0, 0.0, 0.0 ],
		[ 1.0, 0.0, 0.0 ],
		[ 0.0, 0.0, 0.0 ]
	] );
	const SELECT = selFromBools( [ false, true, false ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'selected', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assert.equal( res.m, tc.M );
	assertClose( s[ 0 ], tc.S1, 1e-13, 'S1' );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-12, 'SEP1' );
} );

test( 'dtrsna: n2_complex_pair (job=both, all)', function t() {
	const tc = findCase( 'n2_complex_pair' );
	const T = packCM( 2, [
		[ 0.0, -1.0 ],
		[ 1.0, 0.0 ]
	] );
	const VL = packCM( 2, [
		[ 1.0, 0.0 ],
		[ 0.0, 1.0 ]
	] );
	const VR = packCM( 2, [
		[ 1.0, 0.0 ],
		[ 0.0, 1.0 ]
	] );
	const SELECT = selFromBools( [ true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'all', 2, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, tc.INFO );
	assert.equal( res.m, tc.M );
	assertClose( s[ 0 ], tc.S1, 1e-13, 'S1' );
	assertClose( s[ 1 ], tc.S2, 1e-13, 'S2' );
	assertClose( SEP[ 0 ], tc.SEP1, 1e-12, 'SEP1' );
	assertClose( SEP[ 1 ], tc.SEP2, 1e-12, 'SEP2' );
} );

test( 'dtrsna: complex pair howmny=selected with both endpoints', function t() {
	const T = packCM( 2, [
		[ 0.0, -1.0 ],
		[ 1.0, 0.0 ]
	] );
	const VL = packCM( 2, [
		[ 1.0, 0.0 ],
		[ 0.0, 1.0 ]
	] );
	const VR = packCM( 2, [
		[ 1.0, 0.0 ],
		[ 0.0, 1.0 ]
	] );
	const SELECT = selFromBools( [ true, false ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'selected', 2, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, 0, 'info' );
	assert.equal( res.m, 2, 'pair counted as 2' );
} );

test( 'dtrsna: complex pair howmny=selected, neither endpoint selected', function t() {
	// 3x3 matrix with a 2x2 complex pair in the trailing block; no selection
	// of those columns means the pair-skip branch in the main loop runs.
	const T = packCM( 3, [
		[ 1.0, 0.5, 0.25 ],
		[ 0.0, 0.0, -1.0 ],
		[ 0.0, 1.0, 0.0 ]
	] );
	const VL = packCM( 3, EYE3 );
	const VR = packCM( 3, EYE3 );
	const SELECT = selFromBools( [ true, false, false ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const res = runCM( 'both', 'selected', 3, T, VL, VR, SELECT, 5, s, SEP );
	assert.equal( res.info, 0, 'info' );
	assert.equal( res.m, 1, 'm=1 (only the leading 1x1 selected)' );
} );

test( 'dtrsna: invalid mm < 0 returns info=-13', function t() {
	const m = new Int32Array( 1 );
	const T = packCM( 3, DIAG3 );
	const VL = packCM( 3, EYE3 );
	const VR = packCM( 3, EYE3 );
	const SELECT = selFromBools( [ true, true, true ] );
	const s = new Float64Array( 5 );
	const SEP = new Float64Array( 5 );
	const WORK = new Float64Array( 3 * 9 );
	const IWORK = new Int32Array( 6 );
	const res = dtrsna( 'eigenvalues', 'all', SELECT, 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, s, 1, 0, SEP, 1, 0, -1, m, WORK, 1, 3, 0, IWORK, 1, 0 );
	assert.equal( res, -13, 'returns -13 for invalid mm' );
} );

test( 'dtrsna: IWORK shorter than the declared 2*(N-1) throws RangeError with job = eigenvalues too (ticket 0107)', function t() {
	const N = 3;
	function call( job, IWORK ) {
		return dtrsna( job, 'all', new Uint8Array( N ), 1, 0, N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, N, new Int32Array( 1 ), new Float64Array( N * ( N + 6 ) ), 1, N, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	}
	assert.throws( function eigenvalues() {
		call( 'eigenvalues', new Int32Array( ( 2 * ( N - 1 ) ) - 1 ) );
	}, /IWORK array must have at least 4 elements from offset 0/ );
	assert.throws( function both() {
		call( 'both', new Int32Array( ( 2 * ( N - 1 ) ) - 1 ) );
	}, /IWORK array must have at least 4 elements from offset 0/ );
	assert.doesNotThrow( function atMinimum() {
		call( 'eigenvalues', new Int32Array( 2 * ( N - 1 ) ) );
	});
});

test( 'dtrsna: SEP does not depend on an earlier call whose reordering failed (dtrexc info 1 leaves ILST elsewhere)', function t() {
	// Two standardized 2x2 blocks with nearly equal eigenvalues and a huge coupling: moving the second block to the top is rejected by dlaexc (dtrexc returns 1 with ILST at the block's position).
	const A = new Float64Array( [ 1, -6.56172594571381e-13, 0, 0, 4490074.019725907, 1, 0, 0, 0.00008227073339810479, 10.394797764700535, 1.0000569391415448, -6.427639308750885e-10, -0.5738553051660918, -0.20028119467416122, 9160.761510181752, 1.0000569391415448 ] );
	const B = packCM( 3, [ [ 1.0, 0.0, 0.0 ], [ 0.0, 3.0, 0.0 ], [ 0.0, 0.0, 4.0 ] ] );
	const expected = [ 2.0, 1.0, 1.0 ];
	let SEP;
	let res;
	let i;
	function runB( msg ) {
		SEP = new Float64Array( 3 );
		res = runCM( 'eigenvectors', 'all', 3, new Float64Array( B ), new Float64Array( 9 ), new Float64Array( 9 ), new Uint8Array( 3 ), 3, new Float64Array( 3 ), SEP );
		assert.equal( res.info, 0, msg + ': info' );
		for ( i = 0; i < 3; i++ ) {
			assertClose( SEP[ i ], expected[ i ], 1e-14, msg + ': SEP[' + i + ']' );
		}
	}
	runB( 'before' );
	res = runCM( 'eigenvectors', 'all', 4, new Float64Array( A ), new Float64Array( 16 ), new Float64Array( 16 ), new Uint8Array( 4 ), 4, new Float64Array( 4 ), new Float64Array( 4 ) );
	assert.equal( res.info, 0, 'info (a failed reordering is not an error of dtrsna)' );
	runB( 'after' );
} );
