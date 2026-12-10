
/* eslint-disable max-len, max-lines, no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasd2 from './../lib/strided.js';

// FIXTURES //

import basic_nl2_nr2_sqre0 from './fixtures/basic_nl2_nr2_sqre0.json' with { type: 'json' };
import sqre1_nl2_nr2 from './fixtures/sqre1_nl2_nr2.json' with { type: 'json' };
import nl3_nr3_sqre0 from './fixtures/nl3_nr3_sqre0.json' with { type: 'json' };
import deflation_close_values from './fixtures/deflation_close_values.json' with { type: 'json' };
import minimal_nl1_nr1 from './fixtures/minimal_nl1_nr1.json' with { type: 'json' };
import sqre1_nl1_nr1 from './fixtures/sqre1_nl1_nr1.json' with { type: 'json' };
import givens_deflation from './fixtures/givens_deflation.json' with { type: 'json' };
import all_deflated from './fixtures/all_deflated.json' with { type: 'json' };
import tiny_dsigma2 from './fixtures/tiny_dsigma2.json' with { type: 'json' };
import boundary_tol from './fixtures/boundary_tol.json' with { type: 'json' };
import zero_tol_signed_zero from './fixtures/zero_tol_signed_zero.json' with { type: 'json' };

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
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Runs a dlasd2 test case given a named fixture.
*
* @private
* @param {Object} tc - test case from fixture
* @param {integer} nl - nl
* @param {integer} nr - nr
* @param {integer} sqre - sqre
* @param {number} alpha - alpha
* @param {number} beta - beta
* @param {Float64Array} din - initial D values
* @param {Array<integer>} idxqIn - the reference's initial IDXQ values (1-based; passed 0-based)
*/
function runCase( tc, nl, nr, sqre, alpha, beta, din, idxqIn ) {
	let i;

	const n = nl + nr + 1;
	const m = n + sqre;
	const tol = 1e-14;

	const d = new Float64Array( n );
	for ( i = 0; i < n; i++ ) {
		d[ i ] = din[ i ];
	}
	const z = new Float64Array( m );
	const U = new Float64Array( n * n );
	for ( i = 0; i < n; i++ ) {
		U[ i * n + i ] = 1.0; // identity, column-major: U(i,i) = 1
	}
	const VT = new Float64Array( m * m );
	for ( i = 0; i < m; i++ ) {
		VT[ i * m + i ] = 1.0; // identity, column-major
	}
	const DSIGMA = new Float64Array( n );
	const U2 = new Float64Array( n * n );
	const VT2 = new Float64Array( m * m );
	const IDXP = new Int32Array( n );
	const IDX = new Int32Array( n );
	const IDXC = new Int32Array( n );
	const IDXQ = new Int32Array( m );
	for ( i = 0; i < idxqIn.length; i++ ) {
		IDXQ[ i ] = idxqIn[ i ] - 1;
	}
	const COLTYP = new Int32Array( Math.max( n, 4 ) );
	const K2 = new Int32Array( 1 );

	// Call: column-major strides: strideU1=1, strideU2=n, etc.
	const info = dlasd2(nl, nr, sqre, K2, d, 1, 0, z, 1, 0, alpha, beta, U, 1, n, 0, VT, 1, m, 0, DSIGMA, 1, 0, U2, 1, n, 0, VT2, 1, m, 0, IDXP, 1, 0, IDX, 1, 0, IDXC, 1, 0, IDXQ, 1, 0, COLTYP, 1, 0);

	assert.equal( info, tc.info, 'info' );
	assert.equal( K2[ 0 ], tc.K, 'K' );

	assertArrayClose( toArray( d ), tc.D, tol, 'D' );
	assertArrayClose( toArray( z.subarray( 0, n ) ), tc.Z, tol, 'Z' );
	assertArrayClose( toArray( DSIGMA ), tc.DSIGMA, tol, 'DSIGMA' );

	// U is N x N column-major (packed)
	assertArrayClose( toArray( U ), tc.U, tol, 'U' );

	// VT is M x M column-major (packed)
	assertArrayClose( toArray( VT ), tc.VT, tol, 'VT' );

	// U2 is N x N column-major (packed)
	assertArrayClose( toArray( U2 ), tc.U2, tol, 'U2' );

	// VT2 is M x M column-major (packed)
	assertArrayClose( toArray( VT2 ), tc.VT2, tol, 'VT2' );

	// Index arrays: 0-based, the 1-based fixture values minus one
	for ( i = 0; i < n; i++ ) {
		assert.equal( IDXP[ i ], expectedIndex( tc.IDXP )[ i ], 'IDXP[' + i + ']' );
	}
	for ( i = 0; i < n; i++ ) {
		assert.equal( IDX[ i ], expectedIndex( tc.IDX )[ i ], 'IDX[' + i + ']' );
	}
	for ( i = 0; i < n; i++ ) {
		assert.equal( IDXC[ i ], expectedIndex( tc.IDXC )[ i ], 'IDXC[' + i + ']' );
	}
	for ( i = 0; i < n; i++ ) {
		assert.equal( IDXQ[ i ], minusOne( tc.IDXQ )[ i ], 'IDXQ[' + i + ']' );
	}
	for ( i = 0; i < 4; i++ ) {
		assert.equal( COLTYP[ i ], tc.COLTYP[ i ], 'COLTYP[' + i + ']' );
	}
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Asserts that two arrays are bit-identical (`Object.is`, so `-0` differs from `+0`).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayIdentical( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Runs a dlasd2 case with identity U, identity VT overwritten at given entries, and compares every output bit for bit with the fixture.
*
* @private
* @param {Object} tc - test case from fixture
* @param {integer} nl - nl
* @param {integer} nr - nr
* @param {integer} sqre - sqre
* @param {number} alpha - alpha
* @param {number} beta - beta
* @param {Array<number>} din - initial D values
* @param {Array<integer>} idxqIn - the reference's initial IDXQ values (1-based; passed 0-based)
* @param {Array<Array>} vtSet - `[ i, j, value ]` entries (1-based) written into VT
*/
function runExactCase( tc, nl, nr, sqre, alpha, beta, din, idxqIn, vtSet ) {
	let i;

	const n = nl + nr + 1;
	const m = n + sqre;
	const d = new Float64Array( din );
	const z = new Float64Array( m );
	const U = new Float64Array( n * n );
	for ( i = 0; i < n; i++ ) {
		U[ ( i * n ) + i ] = 1.0;
	}
	const VT = new Float64Array( m * m );
	for ( i = 0; i < m; i++ ) {
		VT[ ( i * m ) + i ] = 1.0;
	}
	for ( i = 0; i < vtSet.length; i++ ) {
		VT[ ( vtSet[ i ][ 0 ] - 1 ) + ( ( vtSet[ i ][ 1 ] - 1 ) * m ) ] = vtSet[ i ][ 2 ];
	}
	const DSIGMA = new Float64Array( n );
	const U2 = new Float64Array( n * n );
	const VT2 = new Float64Array( m * m );
	const IDXP = new Int32Array( n );
	const IDX = new Int32Array( n );
	const IDXC = new Int32Array( n );
	const IDXQ = new Int32Array( minusOne( idxqIn ) );
	const COLTYP = new Int32Array( Math.max( n, 4 ) );
	const K = new Int32Array( 1 );
	const info = dlasd2( nl, nr, sqre, K, d, 1, 0, z, 1, 0, alpha, beta, U, 1, n, 0, VT, 1, m, 0, DSIGMA, 1, 0, U2, 1, n, 0, VT2, 1, m, 0, IDXP, 1, 0, IDX, 1, 0, IDXC, 1, 0, IDXQ, 1, 0, COLTYP, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( K[ 0 ], tc.K, 'K' );
	assertArrayIdentical( toArray( d ), tc.D, 'D' );
	assertArrayIdentical( toArray( z ), tc.Z, 'Z' );
	assertArrayIdentical( toArray( DSIGMA ), tc.DSIGMA, 'DSIGMA' );
	assertArrayIdentical( toArray( U ), tc.U, 'U' );
	assertArrayIdentical( toArray( VT ), tc.VT, 'VT' );
	assertArrayIdentical( toArray( U2 ), tc.U2, 'U2' );
	assertArrayIdentical( toArray( VT2 ), tc.VT2, 'VT2' );
	assert.deepEqual( toArray( IDXP ), expectedIndex( tc.IDXP ), 'IDXP' );
	assert.deepEqual( toArray( IDX ), expectedIndex( tc.IDX ), 'IDX' );
	assert.deepEqual( toArray( IDXC ), expectedIndex( tc.IDXC ), 'IDXC' );
	assert.deepEqual( toArray( IDXQ ), minusOne( tc.IDXQ ), 'IDXQ' );
	assert.deepEqual( toArray( COLTYP ).slice( 0, 4 ), tc.COLTYP, 'COLTYP' );
}

// TESTS //


/**
* Returns the 0-based values the JS writes for a reference fixture's 1-based index array (IDXP, IDX or IDXC): entries 2..N minus one. Neither writes the first entry, which keeps the zero both start with.
*
* @private
* @param {Array<integer>} ref - 1-based fixture values
* @returns {Array<integer>} expected 0-based values
*/
function expectedIndex( ref ) {
	return ref.map( function shift( v, i ) {
		return ( i > 0 ) ? v - 1 : v;
	});
}

/**
* Returns the reference's 1-based values minus one.
*
* @private
* @param {Array<integer>} ref - 1-based values
* @returns {Array<integer>} 0-based values
*/
function minusOne( ref ) {
	return ref.map( function shift( v ) {
		return v - 1;
	});
}

test( 'dlasd2 is a function', function t() {
	assert.equal( typeof dlasd2, 'function' );
});

test( 'dlasd2: basic_nl2_nr2_sqre0 (0-based IDXP, IDX, IDXC, IDXQ = reference minus one)', function t() {
	const tc = basic_nl2_nr2_sqre0;
	runCase( tc, 2, 2, 0, 0.5, 0.7, [ 1.0, 3.0, 0.0, 2.0, 4.0 ], [ 1, 2, 0, 1, 2 ]);
});

test( 'dlasd2: sqre1_nl2_nr2', function t() {
	const tc = sqre1_nl2_nr2;
	runCase( tc, 2, 2, 1, 0.3, 0.4, [ 1.5, 3.5, 0.0, 2.5, 5.0 ], [ 1, 2, 0, 1, 2 ]);
});

test( 'dlasd2: nl3_nr3_sqre0', function t() {
	const tc = nl3_nr3_sqre0;
	runCase( tc, 3, 3, 0, 0.6, 0.8, [ 0.5, 1.5, 2.5, 0.0, 1.0, 2.0, 3.0 ], [ 1, 2, 3, 0, 1, 2, 3 ]);
});

test( 'dlasd2: deflation_close_values', function t() {
	const tc = deflation_close_values;
	runCase( tc, 2, 2, 0, 0.5, 0.5, [ 1.0, 2.0, 0.0, 1.0, 3.0 ], [ 1, 2, 0, 1, 2 ]);
});

test( 'dlasd2: minimal_nl1_nr1', function t() {
	const tc = minimal_nl1_nr1;
	runCase( tc, 1, 1, 0, 0.8, 0.6, [ 2.0, 0.0, 4.0 ], [ 1, 0, 1 ]);
});

test( 'dlasd2: sqre1_nl1_nr1', function t() {
	const tc = sqre1_nl1_nr1;
	runCase( tc, 1, 1, 1, 0.4, 0.9, [ 3.0, 0.0, 5.0 ], [ 1, 0, 1 ]);
});

test( 'dlasd2: givens_deflation (close values with non-tiny Z; 0-based index arrays = reference minus one)', function t() {
	let i;

	const tc = givens_deflation;
	const n = 5;
	const m = 5;
	const tol = 1e-14;
	const d = new Float64Array( [ 5.0, 10.0, 0.0, 5.0, 15.0 ] );
	const z = new Float64Array( m );
	const U = new Float64Array( n * n );
	for ( i = 0; i < n; i++ ) {
		U[ i * n + i ] = 1.0;
	}
	const VT = new Float64Array( m * m );
	for ( i = 0; i < m; i++ ) {
		VT[ i * m + i ] = 1.0;
	}
	VT[ 0 + 2 * m ] = 0.3;
	VT[ 1 + 2 * m ] = 0.4;
	VT[ 2 + 2 * m ] = 0.5;
	VT[ 3 + 3 * m ] = 0.6;
	VT[ 4 + 3 * m ] = 0.7;
	const DSIGMA = new Float64Array( n );
	const U2 = new Float64Array( n * n );
	const VT2 = new Float64Array( m * m );
	const IDXP = new Int32Array( n );
	const IDX = new Int32Array( n );
	const IDXC = new Int32Array( n );
	const IDXQ = new Int32Array( [ 0, 1, -1, 0, 1 ] ); // the reference's 1 2 0 1 2 minus one (the third entry is unused)
	const COLTYP = new Int32Array( Math.max( n, 4 ) );
	const K2 = new Int32Array( 1 );
	const info = dlasd2(2, 2, 0, K2, d, 1, 0, z, 1, 0, 2.0, 3.0, U, 1, n, 0, VT, 1, m, 0, DSIGMA, 1, 0, U2, 1, n, 0, VT2, 1, m, 0, IDXP, 1, 0, IDX, 1, 0, IDXC, 1, 0, IDXQ, 1, 0, COLTYP, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assert.equal( K2[ 0 ], tc.K, 'K' );
	assertArrayClose( toArray( d ), tc.D, tol, 'D' );
	assertArrayClose( toArray( z.subarray( 0, n ) ), tc.Z, tol, 'Z' );
	assertArrayClose( toArray( DSIGMA ), tc.DSIGMA, tol, 'DSIGMA' );
	assertArrayClose( toArray( U ), tc.U, tol, 'U' );
	assertArrayClose( toArray( VT ), tc.VT, tol, 'VT' );
	assertArrayClose( toArray( U2 ), tc.U2, tol, 'U2' );
	assertArrayClose( toArray( VT2 ), tc.VT2, tol, 'VT2' );
	for ( i = 0; i < n; i++ ) {
		assert.equal( IDXP[ i ], expectedIndex( tc.IDXP )[ i ], 'IDXP[' + i + ']' );
		assert.equal( IDX[ i ], expectedIndex( tc.IDX )[ i ], 'IDX[' + i + ']' );
		assert.equal( IDXC[ i ], expectedIndex( tc.IDXC )[ i ], 'IDXC[' + i + ']' );
		assert.equal( IDXQ[ i ], minusOne( tc.IDXQ )[ i ], 'IDXQ[' + i + ']' );
	}
	for ( i = 0; i < 4; i++ ) {
		assert.equal( COLTYP[ i ], tc.COLTYP[ i ], 'COLTYP[' + i + ']' );
	}
});

test( 'dlasd2: all_deflated (tiny alpha/beta)', function t() {
	const tc = all_deflated;
	runCase( tc, 2, 1, 0, 1.0e-20, 1.0e-20, [ 1.0, 2.0, 0.0, 3.0 ], [ 1, 2, 0, 1 ]);
});

test( 'dlasd2: tiny_dsigma2 (DSIGMA(2) replacement)', function t() {
	const tc = tiny_dsigma2;
	runCase( tc, 2, 1, 0, 1.0, 1.0, [ 1.0e-20, 2.0, 0.0, 3.0 ], [ 1, 2, 0, 1 ]);
});

test( 'dlasd2: z component between 8*DLAMCH(E)*max|D| and 8*DLAMCH(P)*max|D| is not deflated (ticket 0089)', function t() {
	// Reference: EPS = DLAMCH('Epsilon') = 2^-53 and TOL = 8*EPS*MAX(|D(N)|, |ALPHA|, |BETA|) = 16*2^-53 = 2^-49 ~ 1.78e-15. With VT(1,2) = 2.5e-15, Z(2) = ALPHA*VT(1,2) = 2.5e-15 > TOL, so the reference keeps it and K = 3. With EPS = 2^-52, TOL = 2^-48 ~ 3.55e-15 and Z(2) would be deflated (K = 2). Expected values are the output of the reference Fortran DLASD2 for these inputs.
	let i;
	const d = new Float64Array( [ 1.0, 0.0, 2.0 ] );
	const z = new Float64Array( 3 );
	const U = new Float64Array( 9 );
	const VT = new Float64Array( 9 );
	for ( i = 0; i < 3; i++ ) {
		U[ ( i * 3 ) + i ] = 1.0;
		VT[ ( i * 3 ) + i ] = 1.0;
	}
	VT[ 3 ] = 2.5e-15; // VT(1,2), column-major
	const DSIGMA = new Float64Array( 3 );
	const U2 = new Float64Array( 9 );
	const VT2 = new Float64Array( 9 );
	const IDXP = new Int32Array( 3 );
	const IDX = new Int32Array( 3 );
	const IDXC = new Int32Array( 3 );
	const IDXQ = new Int32Array( [ 0, -1, 0 ] ); // the reference's 1 0 1 minus one (the second entry is unused)
	const COLTYP = new Int32Array( 4 );
	const K = new Int32Array( 1 );
	const info = dlasd2( 1, 1, 0, K, d, 1, 0, z, 1, 0, 1.0, 1.0, U, 1, 3, 0, VT, 1, 3, 0, DSIGMA, 1, 0, U2, 1, 3, 0, VT2, 1, 3, 0, IDXP, 1, 0, IDX, 1, 0, IDXC, 1, 0, IDXQ, 1, 0, COLTYP, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( K[ 0 ], 3, 'K' );
	assert.deepEqual( toArray( z ), [ 1.0, 2.5e-15, 1.0 ], 'Z' );
	assert.deepEqual( toArray( DSIGMA ), [ 0.0, 1.0, 2.0 ], 'DSIGMA' );
});

test( 'dlasd2: deflation tests exactly at TOL (ticket 0136)', function t() {
	// ALPHA = BETA = 1 and max|D| < 1, so TOL = 8*DLAMCH('E') = 2^-50 exactly. Sorted D(2:5) = 0.125, 0.25, 0.25+TOL, 0.875 with Z = TOL, 0.5, 0.5, TOL: the first pass deflates Z(2) = TOL (`<=`, not `<`), the main loop deflates Z(5) = TOL and rotates D(4)-D(3) = TOL away, and |Z1| = |-TOL| = TOL gives Z(1) = +TOL rather than Z1. Expected values are the reference DLASD2 output.
	const tolv = 8.0 * ( Number.EPSILON / 2.0 );
	runExactCase( boundary_tol, 2, 2, 0, 1.0, 1.0, [ 0.125, 0.25, 0.0, 0.25 + tolv, 0.875 ], [ 1, 2, 0, 1, 2 ], [ [ 1, 3, tolv ], [ 2, 3, 0.5 ], [ 3, 3, -tolv ], [ 4, 4, 0.5 ], [ 5, 4, tolv ] ] );
});

test( 'dlasd2: TOL = 0 with signed zeros (ticket 0136)', function t() {
	// ALPHA = BETA = 0 and D = -0 give TOL = HLFTOL = +0. |DSIGMA(2)| = |-0| <= HLFTOL replaces DSIGMA(2) (and so D(2)) by +0, and |Z1| = |0*(-1)| <= TOL sets Z(1) = TOL = +0 rather than Z1 = -0. Expected values are the reference DLASD2 output.
	runExactCase( zero_tol_signed_zero, 1, 1, 0, 0.0, 0.0, [ -0.0, -0.0, -0.0 ], [ 1, 0, 1 ], [ [ 2, 2, -1.0 ] ] );
});
