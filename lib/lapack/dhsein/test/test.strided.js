/* eslint-disable no-restricted-syntax, max-len, max-statements, vars-on-top, require-jsdoc */

// MODULES //

import test from 'node:test';
import fs from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dhsein from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = fs.readFileSync( path.join( fixtureDir, 'dhsein.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
} );

const H4SYM = [
	[ 4.0, 3.0, 2.0, 1.0 ],
	[ 1.0, 4.0, 3.0, 2.0 ],
	[ 0.0, 1.0, 4.0, 3.0 ],
	[ 0.0, 0.0, 1.0, 4.0 ]
];

const H4CPX = [
	[ 0.0, -1.0, 2.0, 1.0 ],
	[ 1.0, 0.0, 1.0, 2.0 ],
	[ 0.0, 1.0, 0.0, -1.0 ],
	[ 0.0, 0.0, 1.0, 0.0 ]
];

const H5TRI = [
	[ 1.0, 2.0, 1.0, 3.0, 0.5 ],
	[ 0.0, 2.0, 1.5, 1.0, 0.5 ],
	[ 0.0, 0.0, 3.0, 2.0, 1.0 ],
	[ 0.0, 0.0, 0.0, 4.0, 1.0 ],
	[ 0.0, 0.0, 0.0, 0.0, 5.0 ]
];

const H5BLK = [
	[ 2.0, 1.0, 0.5, 0.2, 0.1 ],
	[ 1.0, 3.0, 1.0, 0.3, 0.2 ],
	[ 0.0, 1.0, 4.0, 0.4, 0.3 ],
	[ 0.0, 0.0, 0.0, 5.0, 1.0 ],
	[ 0.0, 0.0, 0.0, 1.0, 6.0 ]
];

const H3TRI = [
	[ 1.0, 2.0, 3.0 ],
	[ 0.0, 4.0, 5.0 ],
	[ 0.0, 0.0, 6.0 ]
];

const TOL = 1e-12;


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

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

function packCM( rows, cols, data ) {
	const arr = new Float64Array( rows * cols );
	let i, j;
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			arr[ ( j * rows ) + i ] = data[ i ][ j ];
		}
	}
	return arr;
}

function col( mat, rows, j, n ) {
	const c = new Float64Array( n );
	let i;
	for ( i = 0; i < n; i++ ) {
		c[ i ] = mat[ ( j * rows ) + i ];
	}
	return c;
}

function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}


/**
* Converts a reference `IFAILL`/`IFAILR` (as the Fortran fixture prints it: the 1-based index of the eigenvalue whose eigenvector failed, 0 if it converged) to the JS convention (0-based index, -1 if it converged).
*
* @private
* @param {Array} ref - reference values
* @returns {Array} expected JS values
*/
function expectedIfail( ref ) {
	return ref.map( function sub( v ) {
		return v - 1;
	});
}

// TESTS //

test( 'dhsein: main export is a function', function t() {
	assert.strictEqual( typeof dhsein, 'function', 'is a function' );
} );

test( 'dhsein: side=right all 4x4 (0-based IFAILR)', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'right_all_4x4' );
	const N = 4;
	const mm = 4;
	const H = packCM( N, N, H4SYM );
	const WR = new Float64Array( [ 8.290547, 4.735207, 2.285640, 0.688606 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
	assertArrayClose( toArray( WR ), tc.wr, TOL, 'wr' );
	assertArrayClose( toArray( col( VR, N, 0, N ) ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( toArray( col( VR, N, 1, N ) ), tc.vr2, TOL, 'vr2' );
	assertArrayClose( toArray( IFAILR ), expectedIfail( tc.ifailr ), TOL, 'ifailr' );
} );

test( 'dhsein: side=left all 4x4 (0-based IFAILL)', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'left_all_4x4' );
	const N = 4;
	const mm = 4;
	const H = packCM( N, N, H4SYM );
	const WR = new Float64Array( [ 8.290547, 4.735207, 2.285640, 0.688606 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'left', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
	assertArrayClose( toArray( col( VL, N, 0, N ) ), tc.vl1, TOL, 'vl1' );
	assertArrayClose( toArray( IFAILL ), expectedIfail( tc.ifaill ), TOL, 'ifaill' );
} );

test( 'dhsein: side=both 4x4 complex eigenvalues (0-based IFAILL/IFAILR)', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'both_complex_4x4' );
	const N = 4;
	const mm = 4;
	const H = packCM( N, N, H4CPX );
	const WR = new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const WI = new Float64Array( [ 1.732051, -1.732051, 0.816497, -0.816497 ] );
	const SELECT = new Uint8Array( [ 1, 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'both', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
	assertArrayClose( toArray( col( VR, N, 0, N ) ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( toArray( col( VL, N, 0, N ) ), tc.vl1, TOL, 'vl1' );
	assertArrayClose( toArray( IFAILR ), expectedIfail( tc.ifailr ), TOL, 'ifailr' );
	assertArrayClose( toArray( IFAILL ), expectedIfail( tc.ifaill ), TOL, 'ifaill' );
} );

test( 'dhsein: side=right selective 5x5 (mm < N)', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'right_selective_5x5' );
	const N = 5;
	const mm = 3;
	const H = packCM( N, N, H5TRI );
	const WR = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 0, 1, 0, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
} );

test( 'dhsein: side=both eigsrc=qr block 5x5', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'both_fromqr_block_5x5' );
	const N = 5;
	const mm = 5;
	const H = packCM( N, N, H5BLK );
	const WR = new Float64Array( [ 1.381966, 3.0, 4.618034, 5.5, 5.5 ] );
	const WI = new Float64Array( [ 0.0, 0.0, 0.0, 1.0, -1.0 ] );
	const SELECT = new Uint8Array( [ 1, 1, 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'both', 'qr', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
} );

test( 'dhsein: N=1 side=both', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'n1_both' );
	const N = 1;
	const mm = 1;
	const H = new Float64Array( [ 3.5 ] );
	const WR = new Float64Array( [ 3.5 ] );
	const WI = new Float64Array( [ 0.0 ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( 1 );
	const IFAILR = new Int32Array( 1 );
	m[ 0 ] = 0;
	const res = dhsein( 'both', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
	assertArrayClose( toArray( VR ), tc.vr1, TOL, 'vr1' );
	assertArrayClose( toArray( VL ), tc.vl1, TOL, 'vl1' );
} );

test( 'dhsein: side=right triangular 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = findCase( 'right_triangular_3x3' );
	const N = 3;
	const mm = 3;
	const H = packCM( N, N, H3TRI );
	const WR = new Float64Array( [ 1.0, 4.0, 6.0 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info );
	assert.equal( m[ 0 ], tc.m );
	assertArrayClose( toArray( col( VR, N, 0, N ) ), tc.vr1, TOL, 'vr1' );
} );

test( 'dhsein: N=0 quick return', function t() {
	const m = new Int32Array( 1 );
	const H = new Float64Array( 0 );
	const WR = new Float64Array( 0 );
	const WI = new Float64Array( 0 );
	const SELECT = new Uint8Array( 0 );
	const VL = new Float64Array( 0 );
	const VR = new Float64Array( 0 );
	const WORK = new Float64Array( 0 );
	const IFAILL = new Int32Array( 0 );
	const IFAILR = new Int32Array( 0 );
	m[ 0 ] = 0;
	const res = dhsein( 'both', 'no-source', 'no-init', SELECT, 1, 0, 0, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 0, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, 0, 'info' );
	assert.equal( m[ 0 ], 0, 'm' );
} );

test( 'dhsein: SELECT=all-zero (m=0 quick exit on selection loop)', function t() {
	const m = new Int32Array( 1 );
	const N = 3;
	const mm = 3;
	const H = packCM( N, N, H3TRI );
	const WR = new Float64Array( [ 1.0, 4.0, 6.0 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	const res = dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, 0, 'info' );
	assert.equal( m[ 0 ], 0, 'm=0' );
} );

test( 'dhsein: initv=user (right side)', function t() {
	const m = new Int32Array( 1 );
	const N = 3;
	const mm = 3;
	const H = packCM( N, N, H3TRI );
	const WR = new Float64Array( [ 1.0, 4.0, 6.0 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 0, 0, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );

	// Pre-fill VR column 0 with a user-supplied initial vector.
	VR[ 0 ] = 1.0;
	VR[ 1 ] = 0.0;
	VR[ 2 ] = 1.0;
	m[ 0 ] = 0;
	const res = dhsein( 'right', 'no-source', 'user', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( typeof res, 'number', 'returns info' );
	assert.equal( m[ 0 ], 1, 'm=1' );
} );

test( 'dhsein: throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		const H = new Float64Array( 1 );
		const WR = new Float64Array( 1 );
		const WI = new Float64Array( 1 );
		const SELECT = new Uint8Array( 1 );
		const VL = new Float64Array( 1 );
		const VR = new Float64Array( 1 );
		const WORK = new Float64Array( 4 );
		const IFAILL = new Int32Array( 1 );
		const IFAILR = new Int32Array( 1 );
		m[ 0 ] = 0;
		dhsein( 'invalid', 'no-source', 'no-init', SELECT, 1, 0, 1, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 1, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	}, TypeError );
} );

test( 'dhsein: side=both is accepted (regression for isOperationSide bug)', function t() {
	const m = new Int32Array( 1 );
	const N = 1;
	const H = new Float64Array( [ 3.5 ] );
	const WR = new Float64Array( [ 3.5 ] );
	const WI = new Float64Array( [ 0.0 ] );
	const SELECT = new Uint8Array( [ 1 ] );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( 1 );
	const IFAILR = new Int32Array( 1 );
	m[ 0 ] = 0;
	const res = dhsein( 'both', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 1, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, 0, 'info=0' );
	assert.equal( m[ 0 ], 1, 'm=1' );
} );

test( 'dhsein: repeated eigenvalues are perturbed until pairwise distinct (rescan after each perturbation)', function t() {
	const m = new Int32Array( 1 );
	const N = 3;
	const mm = 3;

	// Jordan block: inf-norm 2, so EPS3 = 2*ULP and 1 + k*EPS3 is exact.
	const H = packCM( N, N, [
		[ 1.0, 1.0, 0.0 ],
		[ 0.0, 1.0, 1.0 ],
		[ 0.0, 0.0, 1.0 ]
	] );
	const WR = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	const eps3 = 2.0 * 2.220446049250313e-16;
	m[ 0 ] = 0;
	dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );

	// K=2: perturbed once (vs WR(1)). K=3: first hits WR(1) -> 1+EPS3, then the rescan hits WR(2) -> 1+2*EPS3.
	assert.equal( WR[ 0 ], 1.0, 'wr1' );
	assert.equal( WR[ 1 ], 1.0 + eps3, 'wr2' );
	assert.equal( WR[ 2 ], 1.0 + ( 2.0 * eps3 ), 'wr3' );
} );

test( 'dhsein: EPS3 is scaled by the infinity norm of H (close eigenvalues are perturbed)', function t() {
	const m = new Int32Array( 1 );
	const N = 2;
	const mm = 2;
	const ulp = 2.220446049250313e-16;

	// Inf-norm 2, so EPS3 = 2*ULP; |WR(2)-WR(1)| = ULP < EPS3 forces WR(2) += EPS3. A zero norm would give EPS3 = SMLNUM and no perturbation.
	const H = packCM( N, N, [
		[ 1.0, 1.0 ],
		[ 0.0, 1.0 ]
	] );
	const WR = new Float64Array( [ 1.0, 1.0 + ulp ] );
	const WI = new Float64Array( N );
	const SELECT = new Uint8Array( [ 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm );
	const IFAILR = new Int32Array( mm );
	m[ 0 ] = 0;
	dhsein( 'right', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( WR[ 0 ], 1.0, 'wr1' );
	assert.equal( WR[ 1 ], 1.0 + ulp + ( 2.0 * ulp ), 'wr2' );
} );

test( 'dhsein: side=both, every eigenvector converges: IFAILL/IFAILR are -1 (reference 0) in both columns of a complex pair, entries past M untouched', function t() {
	const tc = findCase( 'both_converged_pair_3x3' );
	const m = new Int32Array( 1 );
	const N = 3;
	const mm = 6;
	const H = packCM( N, N, [
		[ 0.0, -1.0, 1.0 ],
		[ 1.0, 0.0, 1.0 ],
		[ 0.0, 0.0, 2.0 ]
	] );
	const WR = new Float64Array( [ 0.0, 0.0, 2.0 ] );
	const WI = new Float64Array( [ 1.0, -1.0, 0.0 ] );
	const SELECT = new Uint8Array( [ 1, 1, 1 ] );
	const VL = new Float64Array( N * mm );
	const VR = new Float64Array( N * mm );
	const WORK = new Float64Array( ( N + 2 ) * N );
	const IFAILL = new Int32Array( mm ).fill( 99 );
	const IFAILR = new Int32Array( mm ).fill( 99 );
	const res = dhsein( 'both', 'no-source', 'no-init', SELECT, 1, 0, N, H, 1, N, 0, WR, 1, 0, WI, 1, 0, VL, 1, N, 0, VR, 1, N, 0, mm, m, WORK, 1, 0, IFAILL, 1, 0, IFAILR, 1, 0 );
	assert.equal( res, tc.info, 'info' );
	assert.equal( m[ 0 ], tc.m, 'm' );
	assert.deepEqual( toArray( IFAILL.slice( 0, tc.m ) ), expectedIfail( tc.ifaill.slice( 0, tc.m ) ), 'ifaill' );
	assert.deepEqual( toArray( IFAILR.slice( 0, tc.m ) ), expectedIfail( tc.ifailr.slice( 0, tc.m ) ), 'ifailr' );
	assert.deepEqual( toArray( IFAILL.slice( tc.m ) ), tc.ifaill.slice( tc.m ), 'ifaill past M (untouched)' );
	assert.deepEqual( toArray( IFAILR.slice( tc.m ) ), tc.ifailr.slice( tc.m ), 'ifailr past M (untouched)' );
});
