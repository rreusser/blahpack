/* eslint-disable no-restricted-syntax, max-lines-per-function */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztrevc from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'ztrevc.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Returns a test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case data
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Asserts two numbers are close.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts two arrays are element-wise close.
*
* @private
* @param {Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Creates a Complex128Array from interleaved Float64 data.
*
* @private
* @param {Array} data - interleaved real/imag values
* @returns {Complex128Array} complex array
*/
function makeComplex( data ) {
	let i;
	const arr = new Complex128Array( data.length / 2 );
	const view = reinterpret( arr, 0 );
	for ( i = 0; i < data.length; i++ ) {
		view[ i ] = data[ i ];
	}
	return arr;
}

/**
* Creates a 3x3 upper triangular test matrix T.
*
* @private
* @returns {Complex128Array} 3x3 upper triangular matrix in column-major
*/
function makeT3() {
	// Col 0: (2+i, 0, 0); Col 1: (1+0.5i, 3-i, 0); Col 2: (0.5-0.5i, 1+i, 4+0.5i)
	return makeComplex([
		2,
		1,
		0,
		0,
		0,
		0,
		1,
		0.5,
		3,
		-1,
		0,
		0,
		0.5,
		-0.5,
		1,
		1,
		4,
		0.5
	]);
}

/**
* Creates a 4x4 upper triangular test matrix T.
*
* @private
* @returns {Complex128Array} 4x4 upper triangular matrix in column-major
*/
function makeT4() {
	return makeComplex([
		1,
		0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		-1,
		3,
		1,
		0,
		0,
		0,
		0,
		0.5,
		0.5,
		1,
		-0.5,
		2,
		-1,
		0,
		0,
		1,
		0,
		0.5,
		1,
		1.5,
		0,
		4,
		0
	]);
}

/**
* Converts a Float64 view to a plain array.
*
* @private
* @param {Float64Array} view - Float64 view
* @returns {Array} plain array
*/
function toArray( view ) {
	let i;
	const out = [];
	for ( i = 0; i < view.length; i++ ) {
		out.push( view[ i ] );
	}
	return out;
}


// TESTS //

test( 'ztrevc: right_all_3x3', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right_all_3x3' );
	const T = makeT3();
	const VR = new Complex128Array( 9 );
	const VL = new Complex128Array( 9 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrevc( 'right', 'all', new Uint8Array( 3 ), 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, 3, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
});

test( 'ztrevc: left_all_3x3', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left_all_3x3' );
	const T = makeT3();
	const VR = new Complex128Array( 9 );
	const VL = new Complex128Array( 9 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrevc( 'left', 'all', new Uint8Array( 3 ), 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, 3, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VL, 0 ) ), tc.VL, 1e-12, 'VL' );
});

test( 'ztrevc: both_all_3x3', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'both_all_3x3' );
	const T = makeT3();
	const VR = new Complex128Array( 9 );
	const VL = new Complex128Array( 9 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrevc( 'both', 'all', new Uint8Array( 3 ), 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, 3, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
	assertArrayClose( toArray( reinterpret( VL, 0 ) ), tc.VL, 1e-12, 'VL' );
});

test( 'ztrevc: right_selected_3x3', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right_selected_3x3' );
	const T = makeT3();
	const SELECT = new Uint8Array( [ 1, 0, 1 ] );
	const VR = new Complex128Array( 6 );
	const VL = new Complex128Array( 1 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrevc( 'right', 'selected', SELECT, 1, 0, 3, T, 1, 3, 0, VL, 1, 1, 0, VR, 1, 3, 0, 2, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
});

test( 'ztrevc: right_backtransform_3x3', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'right_backtransform_3x3' );
	const T = makeT3();
	const VL = new Complex128Array( 9 );
	const VR = makeComplex([
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		0
	]);
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = ztrevc( 'right', 'backtransform', new Uint8Array( 3 ), 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, 3, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
});

test( 'ztrevc: both_all_1x1', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'both_all_1x1' );
	const T = makeComplex( [ 5, 2 ] );
	const VR = new Complex128Array( 1 );
	const VL = new Complex128Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const info = ztrevc( 'both', 'all', new Uint8Array( 1 ), 1, 0, 1, T, 1, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 1, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
	assertArrayClose( toArray( reinterpret( VL, 0 ) ), tc.VL, 1e-12, 'VL' );
});

test( 'ztrevc: both_all_4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'both_all_4x4' );
	const T = makeT4();
	const VR = new Complex128Array( 16 );
	const VL = new Complex128Array( 16 );
	const WORK = new Complex128Array( 8 );
	const RWORK = new Float64Array( 4 );
	const info = ztrevc( 'both', 'all', new Uint8Array( 4 ), 1, 0, 4, T, 1, 4, 0, VL, 1, 4, 0, VR, 1, 4, 0, 4, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VR, 0 ) ), tc.VR, 1e-12, 'VR' );
	assertArrayClose( toArray( reinterpret( VL, 0 ) ), tc.VL, 1e-12, 'VL' );
});

test( 'ztrevc: left_selected_4x4', function t() {
	const m = new Int32Array( 1 );

	const tc = findCase( 'left_selected_4x4' );
	const T = makeT4();
	const SELECT = new Uint8Array( [ 0, 1, 0, 1 ] );
	const VR = new Complex128Array( 1 );
	const VL = new Complex128Array( 8 );
	const WORK = new Complex128Array( 8 );
	const RWORK = new Float64Array( 4 );
	const info = ztrevc( 'left', 'selected', SELECT, 1, 0, 4, T, 1, 4, 0, VL, 1, 4, 0, VR, 1, 1, 0, 2, m, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( m[ 0 ], tc.m, 'M' );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( reinterpret( VL, 0 ) ), tc.VL, 1e-12, 'VL' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every SIDE x HOWMNY, upper triangular T
// from seven families (well conditioned; equal or nearly equal eigenvalues,
// which the SMIN floor perturbs; off-diagonals up to 1e300; every entry below
// SMLNUM; log-uniform magnitudes; large off-diagonals; nearly equal eigenvalues
// with large off-diagonals), entries with a random phase, the input Q (HOWMNY =
// 'B') or SELECT (HOWMNY = 'S'), and the reference outputs VR, VL and M
// (`test/fortran/test_ztrevc.f90`). Each case runs twice: column-major with
// LDT = LDV = N, the entries of T below the diagonal, WORK, RWORK and (HOWMNY =
// 'A' or 'S') VL and VR poisoned with NaN, one more poisoned column past VL and
// VR, and a distinct sentinel around every array; the outputs must match the
// reference bit for bit, T must come back unchanged, and every slot outside the
// outputs must keep its poison. Then row-major T with LDT > N, VL and VR with a
// row stride of 2 and a padded column stride, a strided SELECT and nonzero
// offsets, which must agree with the first run bit for bit.

const SENT_T = 4.9896007738368e+291; // 2^969
const SENT_V = 2.4948003869184e+291; // 2^968
const SENT_W = 1.2474001934592e+291; // 2^967
const SENT_R = 6.237000967296e+290; // 2^966
const SEL_POISON = 7;

/**
* Returns a battery case's number, or a NaN, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Runs one battery case in a given layout and checks its storage.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout in complex elements (`sT1`, `sT2`, `oT`, `sV1`, `sV2`, `oV`, `sS`, `oS`, `oW`, `oR`, `pad`)
* @param {string} msg - message
* @returns {Object} outputs (`info`, `M`, `VR`, `VL`)
*/
function checkRun( tc, lay, msg ) {
	const N = tc.N;
	const over = ( tc.howmny === 'B' );
	const ncol = ( over ) ? N : tc.M;
	const T = new Complex128Array( lay.oT + ( lay.sT1 * N ) + ( lay.sT2 * N ) + lay.pad );
	const VL = new Complex128Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * ( N + 1 ) ) + lay.pad );
	const VR = new Complex128Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * ( N + 1 ) ) + lay.pad );
	const SELECT = new Uint8Array( lay.oS + ( lay.sS * N ) + lay.pad );
	const WORK = new Complex128Array( lay.oW + ( 2 * N ) + lay.pad );
	const RWORK = new Float64Array( lay.oR + N + lay.pad );
	const M = new Int32Array([ -1 ]);
	const tv = reinterpret( T, 0 );
	const vl = reinterpret( VL, 0 );
	const vr = reinterpret( VR, 0 );
	const wv = reinterpret( WORK, 0 );
	const tin = {};
	const vin = {};
	const out = {};
	let info;
	let idx;
	let i;
	let j;
	tv.fill( SENT_T );
	vl.fill( SENT_V );
	vr.fill( SENT_V );
	wv.fill( SENT_W );
	RWORK.fill( SENT_R );
	SELECT.fill( SEL_POISON );
	wv.fill( NaN, 2 * lay.oW, 2 * ( lay.oW + ( 2 * N ) ) );
	RWORK.fill( NaN, lay.oR, lay.oR + N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) );
			tv[ idx ] = ( i <= j ) ? num( tc.T[ 2 * ( i + ( j * N ) ) ] ) : NaN;
			tv[ idx + 1 ] = ( i <= j ) ? num( tc.T[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ) : NaN;
			tin[ idx ] = true;
		}
		SELECT[ lay.oS + ( j * lay.sS ) ] = ( tc.howmny === 'S' ) ? tc.select[ j ] : SEL_POISON;
	}
	for ( j = 0; j <= N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oV + ( i * lay.sV1 ) + ( j * lay.sV2 ) );
			vin[ idx ] = j;
			vl[ idx ] = ( over && j < N && tc.side !== 'R' ) ? tc.Q[ 2 * ( i + ( j * N ) ) ] : NaN;
			vl[ idx + 1 ] = ( over && j < N && tc.side !== 'R' ) ? tc.Q[ ( 2 * ( i + ( j * N ) ) ) + 1 ] : NaN;
			vr[ idx ] = ( over && j < N && tc.side !== 'L' ) ? tc.Q[ 2 * ( i + ( j * N ) ) ] : NaN;
			vr[ idx + 1 ] = ( over && j < N && tc.side !== 'L' ) ? tc.Q[ ( 2 * ( i + ( j * N ) ) ) + 1 ] : NaN;
		}
	}
	info = ztrevc( { 'R': 'right', 'L': 'left', 'B': 'both' }[ tc.side ], { 'A': 'all', 'B': 'backtransform', 'S': 'selected' }[ tc.howmny ], SELECT, lay.sS, lay.oS, N, T, lay.sT1, lay.sT2, lay.oT, VL, lay.sV1, lay.sV2, lay.oV, VR, lay.sV1, lay.sV2, lay.oV, N, M, WORK, 1, lay.oW, RWORK, 1, lay.oR ); // eslint-disable-line max-len
	out.info = info;
	out.M = M[ 0 ];

	// T comes back unchanged, and nothing outside it is written:
	for ( idx = 0; idx < tv.length; idx += 2 ) {
		if ( tin[ idx ] === void 0 ) {
			assert.ok( tv[ idx ] === SENT_T && tv[ idx + 1 ] === SENT_T, msg + ': T slot ' + ( idx / 2 ) + ' outside the matrix was written' );
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) );
			assert.ok( Object.is( tv[ idx ], ( i <= j ) ? num( tc.T[ 2 * ( i + ( j * N ) ) ] ) : NaN ) && Object.is( tv[ idx + 1 ], ( i <= j ) ? num( tc.T[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ) : NaN ), msg + ': T(' + i + ',' + j + ') changed' );
		}
	}

	// VL and VR: the first ncol columns (of a side asked for) are the output, the rest keeps its poison:
	out.VR = gather( vr, ( tc.side === 'L' ) ? 0 : ncol, 'VR' );
	out.VL = gather( vl, ( tc.side === 'R' ) ? 0 : ncol, 'VL' );
	out.SELECT = [];
	for ( i = 0; i < SELECT.length; i++ ) {
		if ( i >= lay.oS && ( i - lay.oS ) % lay.sS === 0 && ( i - lay.oS ) / lay.sS < N ) {
			out.SELECT.push( SELECT[ i ] );
		} else {
			assert.equal( SELECT[ i ], SEL_POISON, msg + ': slot ' + i + ' outside SELECT was written' );
		}
	}
	for ( i = 0; i < wv.length; i++ ) {
		if ( i < 2 * lay.oW || i >= 2 * ( lay.oW + ( 2 * N ) ) ) {
			assert.ok( wv[ i ] === SENT_W, msg + ': slot ' + i + ' outside WORK was written' );
		}
	}
	for ( i = 0; i < RWORK.length; i++ ) {
		if ( i < lay.oR || i >= lay.oR + N ) {
			assert.ok( RWORK[ i ] === SENT_R, msg + ': slot ' + i + ' outside RWORK was written' );
		}
	}
	return out;

	/**
	* Returns the first `nc` columns of a vector matrix (interleaved), asserting that every other slot keeps its poison.
	*
	* @private
	* @param {Float64Array} v - view
	* @param {NonNegativeInteger} nc - columns written
	* @param {string} name - name
	* @returns {Array} entries
	*/
	function gather( v, nc, name ) {
		const res = [];
		let k;
		for ( k = 0; k < v.length; k += 2 ) {
			if ( vin[ k ] === void 0 ) {
				assert.ok( v[ k ] === SENT_V && v[ k + 1 ] === SENT_V, msg + ': ' + name + ' slot ' + ( k / 2 ) + ' outside the matrix was written' );
			} else if ( vin[ k ] >= nc ) {
				assert.ok( Number.isNaN( v[ k ] ) && Number.isNaN( v[ k + 1 ] ), msg + ': ' + name + ' column ' + vin[ k ] + ' past the output was written' );
			}
		}
		for ( k = 0; k < nc; k++ ) {
			for ( i = 0; i < N; i++ ) {
				idx = 2 * ( lay.oV + ( i * lay.sV1 ) + ( k * lay.sV2 ) );
				res.push( v[ idx ], v[ idx + 1 ] );
			}
		}
		return res;
	}
}

test( 'ztrevc.strided: reference battery (VR, VL, M; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sT1': 1,
		'sT2': 0,
		'oT': 0,
		'sV1': 1,
		'sV2': 0,
		'oV': 0,
		'sS': 1,
		'oS': 0,
		'oW': 0,
		'oR': 0,
		'pad': 3
	};
	const strided = {
		'sT1': 0,
		'sT2': 1,
		'oT': 3,
		'sV1': 2,
		'sV2': 0,
		'oV': 5,
		'sS': 2,
		'oS': 1,
		'oW': 4,
		'oR': 2,
		'pad': 2
	};
	let other;
	let base;
	let tc;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sT2 = tc.N;
		unit.sV2 = tc.N;
		strided.sT1 = tc.N + 2;
		strided.sV2 = ( 2 * tc.N ) + 3;
		base = checkRun( tc, unit, tc.name );
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.M, tc.M, tc.name + ': M' );
		if ( tc.side !== 'L' ) {
			assert.deepStrictEqual( base.VR, tc.VR.map( num ), tc.name + ': VR' );
		}
		if ( tc.side !== 'R' ) {
			assert.deepStrictEqual( base.VL, tc.VL.map( num ), tc.name + ': VL' );
		}
		other = checkRun( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});
