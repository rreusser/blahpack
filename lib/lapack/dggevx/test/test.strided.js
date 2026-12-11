
/* eslint-disable no-restricted-syntax, max-len, max-statements, require-jsdoc, max-statements-per-line, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import trim from '@stdlib/string/trim/lib/index.js';
import dggevxNd from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = trim( readFileSync( path.join( fixtureDir, 'dggevx.jsonl' ), 'utf8' ) ).split( '\n' );
const fixture = lines.map( parse );


// FUNCTIONS //

function parse( line ) {
	return JSON.parse( line );
}

/**
* Converts a reference (1-based) LSCALE/RSCALE array to the 0-based form: entries outside the balanced block are permutation indices, stored 0-based.
*
* @private
* @param {Array} scale - reference scale array
* @param {integer} ilo - reference (1-based) ILO
* @param {integer} ihi - reference (1-based) IHI
* @returns {Array} converted copy
*/
function toZeroBasedScale( scale, ilo, ihi ) {
	const out = scale.slice();
	let i;
	for ( i = 0; i < out.length; i++ ) {
		if ( i < ilo - 1 || i > ihi - 1 ) {
			out[ i ] -= 1;
		}
	}
	return out;
}

function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

function assertClose( actual, expected, tol, msg ) {
	let d;
	if ( expected === 0.0 ) {
		d = Math.abs( actual );
	} else {
		d = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	}
	assert.ok( d <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (err=' + d + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

function fromBalanc( s ) {
	if ( s === 'N' ) { return 'none'; }
	if ( s === 'P' ) { return 'permute'; }
	if ( s === 'S' ) { return 'scale'; }
	return 'both';
}

function fromJob( s ) {
	return ( s === 'V' ) ? 'compute-vectors' : 'no-vectors';
}

function fromSense( s ) {
	if ( s === 'E' ) { return 'eigenvalues'; }
	if ( s === 'V' ) { return 'right-vectors'; }
	if ( s === 'B' ) { return 'both'; }
	return 'none';
}

function makeWorkspace( N, sense ) {
	const wantsv = ( sense === 'right-vectors' || sense === 'both' );
	const wantse = ( sense === 'eigenvalues' );
	let lwork;

	// The reference's minimum (6*N covers every balanc and job):
	if ( wantsv ) {
		lwork = Math.max( ( sense === 'both' ) ? 10 * N : 6 * N, ( 2 * N * ( N + 4 ) ) + 16 );
	} else if ( wantse ) {
		lwork = Math.max( 1, 10 * N );
	} else {
		lwork = Math.max( 1, 6 * N );
	}
	return {
		'work': new Float64Array( lwork ),
		'iwork': new Int32Array( Math.max( 1, N + 6 ) ),
		'bwork': new Uint8Array( Math.max( 1, N ) )
	};
}

function runSenseCase( name, tol ) {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const abnrm = new Float64Array( 1 );
	const bbnrm = new Float64Array( 1 );
	const tc = findCase( name );
	const N = tc.n;
	const A = new Float64Array( tc.A );
	const B = new Float64Array( tc.B );
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const LSCALE = new Float64Array( N );
	const RSCALE = new Float64Array( N );
	const RCONDE = new Float64Array( N );
	const RCONDV = new Float64Array( N );
	const ws = makeWorkspace( N, fromSense( tc.sense ) );
	const out = dggevxNd( fromBalanc( tc.balanc ), fromJob( tc.jobvl ), fromJob( tc.jobvr ), fromSense( tc.sense ), N, A, 1, N, 0, B, 1, N, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, ilo, ihi, LSCALE, 1, 0, RSCALE, 1, 0, abnrm, bbnrm, RCONDE, 1, 0, RCONDV, 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	assert.equal( out, 0, name + ': info' );
	assertArrayClose( ALPHAR, tc.alphar, tol, name + ' alphar' );
	assertArrayClose( ALPHAI, tc.alphai, tol, name + ' alphai' );
	assertArrayClose( BETA, tc.beta, tol, name + ' beta' );
	assertArrayClose( VL, tc.VL, tol, name + ' VL' );
	assertArrayClose( VR, tc.VR, tol, name + ' VR' );
	if ( tc.rconde ) {
		assertArrayClose( RCONDE, tc.rconde, tol, name + ' rconde' );
	}
	if ( tc.rcondv ) {
		assertArrayClose( RCONDV, tc.rcondv, tol, name + ' rcondv' );
	}
}


// TESTS //

test( 'strided: throws for invalid balanc', function t() {
	const ws = makeWorkspace( 0, 'none' );
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'bad', 'no-vectors', 'no-vectors', 'none', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	}, TypeError );
});

test( 'strided: throws for invalid jobvl', function t() {
	const ws = makeWorkspace( 0, 'none' );
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'none', 'bad', 'no-vectors', 'none', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	}, TypeError );
});

test( 'strided: throws for invalid jobvr', function t() {
	const ws = makeWorkspace( 0, 'none' );
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'none', 'no-vectors', 'bad', 'none', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	}, TypeError );
});

test( 'strided: throws for invalid sense', function t() {
	const ws = makeWorkspace( 0, 'none' );
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'none', 'no-vectors', 'no-vectors', 'bad', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const ws = makeWorkspace( 1, 'none' );
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'none', 'no-vectors', 'no-vectors', 'none', -1, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for undersized work array', function t() {
	const N = 4;

	// Provide work that is too small (only 1 element instead of 8*N)
	assert.throws( function throws() {
		const ilo = new Int32Array( 1 );
		const ihi = new Int32Array( 1 );
		const abnrm = new Float64Array( 1 );
		const bbnrm = new Float64Array( 1 );
		dggevxNd( 'none', 'no-vectors', 'no-vectors', 'none', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, abnrm, bbnrm, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( N + 6 ), 1, 0, new Uint8Array( N ), 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for undersized iwork when sense needs it (right-vectors)', function t() {
	const N = 4;
	assert.throws( function throws() {
		dggevxNd( 'none', 'compute-vectors', 'compute-vectors', 'right-vectors', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Int32Array( 1 ), new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1000 ), 1, 0, new Int32Array( N + 5 ), 1, 0, new Uint8Array( N ), 1, 0 );
	}, /IWORK array must have at least 10 elements/ );
});

test( 'strided: throws RangeError for undersized bwork when sense is not none', function t() {
	const N = 4;
	assert.throws( function throws() {
		dggevxNd( 'none', 'no-vectors', 'no-vectors', 'eigenvalues', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Int32Array( 1 ), new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1000 ), 1, 0, new Int32Array( N + 6 ), 1, 0, new Uint8Array( N - 1 ), 1, 0 );
	}, /BWORK array must have at least 4 elements/ );
});

test( 'strided: quick return N=0', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const abnrm = new Float64Array( 1 );
	const bbnrm = new Float64Array( 1 );
	const ws = makeWorkspace( 0, 'none' );
	const out = dggevxNd( 'none', 'no-vectors', 'no-vectors', 'none', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, abnrm, bbnrm, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	assert.equal( out, 0 );
	assert.equal( ilo[ 0 ], 0 );
	assert.equal( ihi[ 0 ], -1 );
});

test( 'strided: column-major fixture (2x2_diag_none)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const abnrm = new Float64Array( 1 );
	const bbnrm = new Float64Array( 1 );
	const tc = findCase( '2x2_diag_none' );
	const N = tc.n;
	const A = new Float64Array( tc.A );
	const B = new Float64Array( tc.B );
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const LSCALE = new Float64Array( N );
	const RSCALE = new Float64Array( N );
	const RCONDE = new Float64Array( N );
	const RCONDV = new Float64Array( N );
	const ws = makeWorkspace( N, 'none' );
	const out = dggevxNd( fromBalanc( tc.balanc ), fromJob( tc.jobvl ), fromJob( tc.jobvr ), 'none', N, A, 1, N, 0, B, 1, N, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, ilo, ihi, LSCALE, 1, 0, RSCALE, 1, 0, abnrm, bbnrm, RCONDE, 1, 0, RCONDV, 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	assert.equal( out, 0 );
	assert.equal( ilo[ 0 ], tc.ilo - 1 );
	assert.equal( ihi[ 0 ], tc.ihi - 1 );
	assertClose( abnrm[ 0 ], tc.abnrm, 1e-12, 'abnrm' );
	assertClose( bbnrm[ 0 ], tc.bbnrm, 1e-12, 'bbnrm' );
	assertArrayClose( ALPHAR, tc.alphar, 1e-12, 'alphar' );
	assertArrayClose( BETA, tc.beta, 1e-12, 'beta' );
	assertArrayClose( LSCALE, toZeroBasedScale( tc.lscale, tc.ilo, tc.ihi ), 1e-12, 'lscale' );
	assertArrayClose( RSCALE, toZeroBasedScale( tc.rscale, tc.ilo, tc.ihi ), 1e-12, 'rscale' );
});

test( 'strided: sense=eigenvalues fixture (4x4_sense_E)', function t() {
	runSenseCase( '4x4_sense_E', 1e-9 );
});

test( 'strided: sense=right-vectors fixture (4x4_sense_V)', function t() {
	runSenseCase( '4x4_sense_V', 1e-9 );
});

test( 'strided: sense=both fixture (4x4_sense_B)', function t() {
	runSenseCase( '4x4_sense_B', 1e-9 );
});

test( 'strided: row-major transposed submit (3x3_triu_both)', function t() {
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const abnrm = new Float64Array( 1 );
	const bbnrm = new Float64Array( 1 );
	let i, j;
	const tc = findCase( '3x3_triu_both' );
	const N = tc.n;
	const A = new Float64Array( N * N );
	const B = new Float64Array( N * N );

	// Transpose A and B from column-major to row-major
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ ( i * N ) + j ] = tc.A[ ( j * N ) + i ];
			B[ ( i * N ) + j ] = tc.B[ ( j * N ) + i ];
		}
	}
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const LSCALE = new Float64Array( N );
	const RSCALE = new Float64Array( N );
	const RCONDE = new Float64Array( N );
	const RCONDV = new Float64Array( N );
	const ws = makeWorkspace( N, 'none' );

	// Row-major strides: strideA1 = N, strideA2 = 1
	const out = dggevxNd( fromBalanc( tc.balanc ), fromJob( tc.jobvl ), fromJob( tc.jobvr ), 'none', N, A, N, 1, 0, B, N, 1, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, N, 1, 0, VR, N, 1, 0, ilo, ihi, LSCALE, 1, 0, RSCALE, 1, 0, abnrm, bbnrm, RCONDE, 1, 0, RCONDV, 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	assert.equal( out, 0 );
	assertArrayClose( ALPHAR, tc.alphar, 1e-12, 'alphar' );
	assertArrayClose( ALPHAI, tc.alphai, 1e-12, 'alphai' );
	assertArrayClose( BETA, tc.beta, 1e-12, 'beta' );
});

/**
* Runs dggevx (strided) on a deterministic pseudo-random N-by-N pair with a WORK of the given length.
*
* @private
* @param {string} balanc - balancing option
* @param {string} jobv - eigenvector option for both sides
* @param {string} sense - condition-number option
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} lwork - WORK length
* @returns {Object} outputs
*/
function runRandom( balanc, jobv, sense, N, lwork ) {
	const A = new Float64Array( N * N );
	const B = new Float64Array( N * N );
	let seed = 31337;
	let i;
	for ( i = 0; i < N * N; i++ ) {
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		A[ i ] = ( seed / 2147483648 ) - 0.5;
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		B[ i ] = ( seed / 2147483648 ) - 0.5;
	}
	const out = {
		'ALPHAR': new Float64Array( N ),
		'ALPHAI': new Float64Array( N ),
		'BETA': new Float64Array( N ),
		'RCONDE': new Float64Array( N ),
		'RCONDV': new Float64Array( N )
	};
	out.info = dggevxNd( balanc, jobv, jobv, sense, N, A, 1, N, 0, B, 1, N, 0, out.ALPHAR, 1, 0, out.ALPHAI, 1, 0, out.BETA, 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Int32Array( 1 ), new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), out.RCONDE, 1, 0, out.RCONDV, 1, 0, new Float64Array( lwork ), 1, 0, new Int32Array( N + 6 ), 1, 0, new Uint8Array( N ), 1, 0 );
	return out;
}

test( 'strided: N=40 (> NB=32) with the reference minimum WORK gives the eigenvalues and condition numbers of an optimal WORK; one element less throws', function t() {
	const N = 40;
	const cases = [
		[ 'both', 'compute-vectors', 'both', ( 2 * N * ( N + 4 ) ) + 16 ],
		[ 'scale', 'compute-vectors', 'none', 6 * N ],
		[ 'permute', 'no-vectors', 'none', 2 * N ],
		[ 'none', 'no-vectors', 'eigenvalues', 10 * N ]
	];
	let opt;
	let lo;
	let c;
	let i;
	for ( c = 0; c < cases.length; c++ ) {
		lo = runRandom( cases[ c ][ 0 ], cases[ c ][ 1 ], cases[ c ][ 2 ], N, cases[ c ][ 3 ] );
		opt = runRandom( cases[ c ][ 0 ], cases[ c ][ 1 ], cases[ c ][ 2 ], N, Math.max( cases[ c ][ 3 ], N + ( N * 32 ) + 4160 ) );
		assert.equal( lo.info, 0, 'info' );
		assert.equal( opt.info, 0, 'info' );
		for ( i = 0; i < N; i++ ) {
			assertClose( lo.ALPHAR[ i ] / lo.BETA[ i ], opt.ALPHAR[ i ] / opt.BETA[ i ], 1e-8, cases[ c ].join( '/' ) + ' alphar/beta[' + i + ']' );
			assertClose( lo.ALPHAI[ i ] / lo.BETA[ i ], opt.ALPHAI[ i ] / opt.BETA[ i ], 1e-8, cases[ c ].join( '/' ) + ' alphai/beta[' + i + ']' );
			assertClose( lo.RCONDE[ i ], opt.RCONDE[ i ], 1e-6, cases[ c ].join( '/' ) + ' rconde[' + i + ']' );

			// RCONDV is an estimate (DTGSNA's DIF), which may move with the sign choices of the Schur form:
			assert.ok( lo.RCONDV[ i ] <= 2.0 * opt.RCONDV[ i ] && opt.RCONDV[ i ] <= 2.0 * lo.RCONDV[ i ], cases[ c ].join( '/' ) + ' rcondv[' + i + ']: ' + lo.RCONDV[ i ] + ' vs ' + opt.RCONDV[ i ] );
		}
		assert.throws( function bad() {
			runRandom( cases[ c ][ 0 ], cases[ c ][ 1 ], cases[ c ][ 2 ], N, cases[ c ][ 3 ] - 1 );
		}, RangeError, cases[ c ].join( '/' ) );
	}
});

test( 'strided: IWORK and BWORK shorter than the declared N+6 and N throw RangeError with sense = none too (ticket 0107)', function t() {
	const N = 4;
	function call( iwork, bwork ) {
		return dggevxNd( 'none', 'no-vectors', 'no-vectors', 'none', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Int32Array( 1 ), new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 2 * N ), 1, 0, iwork, 1, 0, bwork, 1, 0 ); // eslint-disable-line max-len
	}
	assert.throws( function shortIwork() {
		call( new Int32Array( N + 5 ), new Uint8Array( N ) );
	}, /IWORK array must have at least 10 elements from offset 0/ );
	assert.throws( function shortBwork() {
		call( new Int32Array( N + 6 ), new Uint8Array( N - 1 ) );
	}, /BWORK array must have at least 4 elements from offset 0/ );
	assert.doesNotThrow( function atMinimum() {
		call( new Int32Array( N + 6 ), new Uint8Array( N ) );
	});
});


// PROPERTY HELPERS (balancing permutations, no-vectors Hessenberg path) //

/**
* Returns a deterministic pseudo-random generator on [-0.5, 0.5).
*
* @private
* @param {integer} seed - seed
* @returns {Function} generator
*/
function lcg( seed ) {
	let s = seed;
	return function rand() {
		s = ( ( s * 1103515245 ) + 12345 ) % 2147483648;
		return ( s / 2147483648 ) - 0.5;
	};
}

/**
* Builds a column-major pair (A, B) that balancing permutes: row `ri` of both is zero off the diagonal and column `ci` of both is zero off the diagonal (a negative `ri` or `ci` omits that structure). Row 0 is scaled by 100 so that scaling balancing has work to do, and A has a skew part so that some eigenvalues are complex.
*
* @private
* @param {integer} N - order
* @param {integer} seed - seed
* @param {integer} ri - isolated row
* @param {integer} ci - isolated column
* @returns {Object} `{ A, B }`
*/
function permutablePair( N, seed, ri, ci ) {
	const rand = lcg( seed );
	const A = new Float64Array( N * N );
	const B = new Float64Array( N * N );
	let skew;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i < j ) {
				skew = 0.8;
			} else if ( i > j ) {
				skew = -0.8;
			} else {
				skew = 0.0;
			}
			A[ i + ( j * N ) ] = ( rand() + skew ) * ( ( i === 0 ) ? 100.0 : 1.0 );
			B[ i + ( j * N ) ] = ( ( i === j ) ? 4.0 : 0.0 ) + rand();
		}
	}
	for ( j = 0; j < N; j++ ) {
		if ( ri >= 0 && j !== ri ) {
			A[ ri + ( j * N ) ] = 0.0;
			B[ ri + ( j * N ) ] = 0.0;
		}
		if ( ci >= 0 && j !== ci ) {
			A[ j + ( ci * N ) ] = 0.0;
			B[ j + ( ci * N ) ] = 0.0;
		}
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Returns the one-norm of a column-major N-by-N matrix.
*
* @private
* @param {integer} N - order
* @param {Float64Array} M - matrix
* @returns {number} norm
*/
function norm1( N, M ) {
	let best = 0.0;
	let s;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < N; i++ ) {
			s += Math.abs( M[ i + ( j * N ) ] );
		}
		best = Math.max( best, s );
	}
	return best;
}

/**
* Returns component `k` of eigenvector `j` as `[ re, im ]`; a complex-conjugate pair (`ALPHAI[j] > 0`) is stored as columns `j` (real part) and `j+1` (imaginary part).
*
* @private
* @param {Float64Array} V - eigenvectors (column-major)
* @param {integer} N - order
* @param {Float64Array} AI - imaginary parts of alpha
* @param {integer} j - eigenvector index
* @param {integer} k - component index
* @returns {Array} `[ re, im ]`
*/
function component( V, N, AI, j, k ) {
	if ( AI[ j ] > 0.0 ) {
		return [ V[ k + ( j * N ) ], V[ k + ( ( j + 1 ) * N ) ] ];
	}
	if ( AI[ j ] < 0.0 ) {
		return [ V[ k + ( ( j - 1 ) * N ) ], -V[ k + ( j * N ) ] ];
	}
	return [ V[ k + ( j * N ) ], 0.0 ];
}

/**
* Asserts the generalized eigen-residual of every right eigenvector (`beta*A*v - alpha*B*v = 0`) or left eigenvector (`u^H*(beta*A - alpha*B) = 0`, i.e. `(beta*A^T - conj(alpha)*B^T)*u = 0`), relative to the norms.
*
* @private
* @param {integer} N - order
* @param {Float64Array} A - original A (column-major)
* @param {Float64Array} B - original B (column-major)
* @param {Float64Array} AR - real parts of alpha
* @param {Float64Array} AI - imaginary parts of alpha
* @param {Float64Array} BE - beta
* @param {Float64Array} V - eigenvectors (column-major)
* @param {boolean} left - whether `V` holds left eigenvectors
* @param {string} msg - message
*/
function assertResiduals( N, A, B, AR, AI, BE, V, left, msg ) {
	const anrm = norm1( N, A );
	const bnrm = norm1( N, B );
	let vnrm;
	let res;
	let ar;
	let ai;
	let br;
	let rr;
	let ri;
	let cr;
	let ci;
	let a;
	let b;
	let v;
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		ar = AR[ j ];
		ai = ( left ) ? -AI[ j ] : AI[ j ];
		br = BE[ j ];
		vnrm = 0.0;
		res = 0.0;
		for ( i = 0; i < N; i++ ) {
			rr = 0.0;
			ri = 0.0;
			for ( k = 0; k < N; k++ ) {
				a = ( left ) ? A[ k + ( i * N ) ] : A[ i + ( k * N ) ];
				b = ( left ) ? B[ k + ( i * N ) ] : B[ i + ( k * N ) ];
				v = component( V, N, AI, j, k );
				cr = ( br * a ) - ( ar * b );
				ci = -ai * b;
				rr += ( cr * v[ 0 ] ) - ( ci * v[ 1 ] );
				ri += ( cr * v[ 1 ] ) + ( ci * v[ 0 ] );
			}
			res = Math.max( res, Math.hypot( rr, ri ) );
			v = component( V, N, AI, j, i );
			vnrm = Math.max( vnrm, Math.hypot( v[ 0 ], v[ 1 ] ) );
		}
		assert.ok( vnrm > 0.0, msg + ': eigenvector ' + j + ' is zero' );
		assert.ok( res <= 1e-12 * N * vnrm * ( ( Math.abs( br ) * anrm ) + ( Math.hypot( ar, ai ) * bnrm ) ), msg + ': residual of eigenvector ' + j + ' is ' + res );
	}
}

/**
* Returns the eigenvalues `alpha/beta` as `[ re, im ]` pairs sorted by real then imaginary part.
*
* @private
* @param {integer} N - order
* @param {Float64Array} AR - real parts of alpha
* @param {Float64Array} AI - imaginary parts of alpha
* @param {Float64Array} BE - beta
* @returns {Array} sorted eigenvalues
*/
function sortedEigenvalues( N, AR, AI, BE ) {
	const out = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		out.push( [ AR[ i ] / BE[ i ], AI[ i ] / BE[ i ] ] );
	}
	out.sort( function cmp( x, y ) {
		if ( Math.abs( x[ 0 ] - y[ 0 ] ) > 1e-8 * ( 1.0 + Math.abs( x[ 0 ] ) ) ) {
			return x[ 0 ] - y[ 0 ];
		}
		return x[ 1 ] - y[ 1 ];
	});
	return out;
}

/**
* Asserts two sorted eigenvalue lists agree to a relative tolerance.
*
* @private
* @param {Array} actual - actual
* @param {Array} expected - expected
* @param {string} msg - message
*/
function assertEigenvaluesClose( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.hypot( actual[ i ][ 0 ] - expected[ i ][ 0 ], actual[ i ][ 1 ] - expected[ i ][ 1 ] ) <= 1e-10 * ( 1.0 + Math.hypot( expected[ i ][ 0 ], expected[ i ][ 1 ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Runs dggevx on copies of (A, B) and returns the outputs.
*
* @private
* @param {string} balanc - balancing option
* @param {string} jobv - `'compute-vectors'` or `'no-vectors'` (both sides)
* @param {integer} N - order
* @param {Float64Array} A - A (column-major)
* @param {Float64Array} B - B (column-major)
* @returns {Object} outputs
*/
function runPair( balanc, jobv, N, A, B ) {
	const ws = makeWorkspace( N, 'none' );
	const out = {
		'AR': new Float64Array( N ),
		'AI': new Float64Array( N ),
		'BE': new Float64Array( N ),
		'VL': new Float64Array( N * N ),
		'VR': new Float64Array( N * N ),
		'ilo': new Int32Array( 1 ),
		'ihi': new Int32Array( 1 ),
		'LSCALE': new Float64Array( N ),
		'RSCALE': new Float64Array( N )
	};
	out.info = dggevxNd( balanc, jobv, jobv, 'none', N, new Float64Array( A ), 1, N, 0, new Float64Array( B ), 1, N, 0, out.AR, 1, 0, out.AI, 1, 0, out.BE, 1, 0, out.VL, 1, N, 0, out.VR, 1, N, 0, out.ilo, out.ihi, out.LSCALE, 1, 0, out.RSCALE, 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	return out;
}

test( 'strided: quick return N=0 writes ilo = 0 and ihi = -1 over sentinels', function t() {
	const ilo = new Int32Array( [ -99 ] );
	const ihi = new Int32Array( [ -99 ] );
	const ws = makeWorkspace( 0, 'none' );
	const out = dggevxNd( 'both', 'compute-vectors', 'compute-vectors', 'none', 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, ilo, ihi, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, ws.work, 1, 0, ws.iwork, 1, 0, ws.bwork, 1, 0 );
	assert.equal( out, 0 );
	assert.equal( ilo[ 0 ], 0, 'ilo' );
	assert.equal( ihi[ 0 ], -1, 'ihi' );
});

test( 'strided: a pair that balancing permutes (an isolated interior row and column), balanc = permute and both, gives left and right eigenvectors satisfying the eigen-residual', function t() {
	const balancs = [ 'permute', 'both' ];
	const cases = [ [ 5, 7, 1, 3 ], [ 6, 11, 2, 1 ], [ 4, 3, 1, -1 ], [ 4, 5, -1, 2 ] ];
	let out;
	let msg;
	let p;
	let c;
	let i;
	let k;
	for ( k = 0; k < balancs.length; k++ ) {
		for ( i = 0; i < cases.length; i++ ) {
			c = cases[ i ];
			msg = balancs[ k ] + ' case ' + i;
			p = permutablePair( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
			out = runPair( balancs[ k ], 'compute-vectors', c[ 0 ], p.A, p.B );
			assert.equal( out.info, 0, msg + ' info' );
			assert.ok( out.ilo[ 0 ] > 0 || out.ihi[ 0 ] < c[ 0 ] - 1, msg + ': balancing permutes' );
			assertResiduals( c[ 0 ], p.A, p.B, out.AR, out.AI, out.BE, out.VR, false, msg + ' VR' );
			assertResiduals( c[ 0 ], p.A, p.B, out.AR, out.AI, out.BE, out.VL, true, msg + ' VL' );
		}
	}
});

test( 'strided: without vectors, a general pair gives the eigenvalues of the run with vectors (balanc = none, permute, both)', function t() {
	const balancs = [ 'none', 'permute', 'both' ];
	const cases = [ [ 4, 13, -1, -1 ], [ 5, 17, -1, -1 ], [ 5, 7, 1, 3 ] ];
	let ref;
	let out;
	let msg;
	let p;
	let c;
	let i;
	let k;
	for ( k = 0; k < balancs.length; k++ ) {
		for ( i = 0; i < cases.length; i++ ) {
			c = cases[ i ];
			msg = balancs[ k ] + ' case ' + i;
			p = permutablePair( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
			ref = runPair( balancs[ k ], 'compute-vectors', c[ 0 ], p.A, p.B );
			assertResiduals( c[ 0 ], p.A, p.B, ref.AR, ref.AI, ref.BE, ref.VR, false, msg + ' VR' );
			out = runPair( balancs[ k ], 'no-vectors', c[ 0 ], p.A, p.B );
			assert.equal( out.info, 0, msg + ' info' );
			assertEigenvaluesClose( sortedEigenvalues( c[ 0 ], out.AR, out.AI, out.BE ), sortedEigenvalues( c[ 0 ], ref.AR, ref.AI, ref.BE ), msg );
		}
	}
});
