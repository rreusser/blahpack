/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgeql2 from './../../dgeql2/lib/base.js';
import dorg2l from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

// Expected outputs (Q matrices)
import out4x3K3 from './fixtures/4x3_k3.json' with { type: 'json' };
import out3x3K3 from './fixtures/3x3_k3.json' with { type: 'json' };
import out4x2K1 from './fixtures/4x2_k1.json' with { type: 'json' };
import outKZero from './fixtures/k_zero.json' with { type: 'json' };
import out5x3Orthogonal from './fixtures/5x3_orthogonal.json' with { type: 'json' };
import out6x4K4 from './fixtures/6x4_k4.json' with { type: 'json' };


const outputs = {
	'4x3_k3': out4x3K3,
	'3x3_k3': out3x3K3,
	'4x2_k1': out4x2K1,
	'k_zero': outKZero,
	'5x3_orthogonal': out5x3Orthogonal,
	'6x4_k4': out6x4K4
};

// QL factorization inputs: DGEQL2 of the Fortran test's matrices, computed here as the Fortran test does (the
// output fixtures come from DORG2L applied to those factors in the same program).
const inputs = {
	'4x3_ql': factorQL( [ [ 2, 1, 3 ], [ 1, 4, 2 ], [ 3, 2, 5 ], [ 1, 3, 1 ] ] ),
	'3x3_ql': factorQL( [ [ 4, 1, 2 ], [ 3, 2, 1 ], [ 1, 5, 3 ] ] ),
	'4x2_ql': factorQL( [ [ 1, 2 ], [ 3, 4 ], [ 5, 6 ], [ 7, 8 ] ] ),
	'5x3_ql': factorQL( [ [ 1, 2, 1 ], [ 4, 1, 3 ], [ 2, 3, 2 ], [ 1, 1, 4 ], [ 3, 2, 1 ] ] ),
	'6x4_ql': factorQL( [ [ 2, 1, 3, 1 ], [ 1, 4, 2, 3 ], [ 3, 2, 5, 2 ], [ 1, 3, 1, 4 ], [ 2, 1, 4, 1 ], [ 1, 2, 1, 3 ] ] )
};


// FUNCTIONS //

/**
* Computes the QL factorization of a matrix with dgeql2.
*
* @private
* @param {Array<Array<number>>} rows - matrix rows
* @returns {Object} factored `A` (dense column-major) and `TAU`
*/
function factorQL( rows ) {
	const M = rows.length;
	const N = rows[ 0 ].length;
	const A = new Float64Array( M * N );
	const TAU = new Float64Array( Math.min( M, N ) );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			A[ ( j * M ) + i ] = rows[ i ][ j ];
		}
	}
	dgeql2( M, N, A, 1, M, 0, TAU, 1, 0, new Float64Array( N ), 1, 0 );
	return {
		'A': Array.from( A ),
		'TAU': Array.from( TAU )
	};
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* The inputs come from dgeql2, whose dlarfg calls dnrm2, which keeps its own summation order in the default mode
* (ticket 0133).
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
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: the factors come from dgeql2, whose dlarfg calls dnrm2 (it keeps its own summation order, ticket 0133), so entries at rounding level (mathematically zero) can differ from
	// the reference by rounding, which only the array's scale can judge.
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
* Load fixture matrix (dense M*N column-major) into a Float64Array with LDA stride.
*
* Fixture stores M elements per column (no padding). This function
* unpacks into a buffer with row stride 1 and column stride LDA.
*
* @param {Array} data - dense column-major data (M*N elements)
* @param {number} M - number of rows
* @param {number} N - number of columns
* @param {number} LDA - leading dimension (>= M)
* @returns {Float64Array} buffer of size LDA*N
*/
function loadMatrix( data, M, N, LDA ) {
	const A = new Float64Array( LDA * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			A[ j * LDA + i ] = data[ j * M + i ];
		}
	}
	return A;
}

/**
* Extract M-by-N submatrix from column-major flat array with leading dim LDA.
*
* @param {Float64Array} A - flat column-major array
* @param {number} LDA - leading dimension (row stride)
* @param {number} M - number of rows
* @param {number} N - number of columns
* @returns {Array} extracted values in column-major order (M*N elements)
*/
function extractMatrix( A, LDA, M, N ) {
	const out = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( A[ j * LDA + i ] );
		}
	}
	return out;
}


// TESTS //

test( 'dorg2l: 4x3, K=3 (M > N, full K)', function t() {

	const expected = outputs[ '4x3_k3' ];
	const inp = inputs[ '4x3_ql' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const A = loadMatrix( inp.A, 4, 3, LDA );
	const info = dorg2l( 4, 3, 3, A, 1, LDA, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, 4, 3 );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
});

test( 'dorg2l: 3x3, K=3 (square)', function t() {

	const expected = outputs[ '3x3_k3' ];
	const inp = inputs[ '3x3_ql' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const A = loadMatrix( inp.A, 3, 3, LDA );
	const info = dorg2l( 3, 3, 3, A, 1, LDA, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, 3, 3 );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
});

test( 'dorg2l: 4x2, K=1 (K < N, partial reflectors)', function t() {

	const expected = outputs[ '4x2_k1' ];
	const inp = inputs[ '4x2_ql' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const A = loadMatrix( inp.A, 4, 2, LDA );
	const info = dorg2l( 4, 2, 1, A, 1, LDA, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, 4, 2 );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
});

test( 'dorg2l: K=0 (identity columns)', function t() {

	const expected = outputs[ 'k_zero' ];
	const WORK = new Float64Array( 4 );
	const TAU = new Float64Array( 1 );
	const LDA = 6;
	const A = new Float64Array( LDA * 2 );
	A[ 0 ] = 99.0;
	A[ LDA ] = 88.0;
	A[ 1 ] = 77.0;
	A[ LDA + 1 ] = 66.0;
	A[ 2 ] = 55.0;
	A[ LDA + 2 ] = 44.0;
	const info = dorg2l( 3, 2, 0, A, 1, LDA, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, 3, 2 );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
});

test( 'dorg2l: N=0 quick return', function t() {

	const WORK = new Float64Array( 1 );
	const TAU = new Float64Array( 1 );
	const A = new Float64Array( 6 );
	const info = dorg2l( 3, 0, 0, A, 1, 6, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
});

test( 'dorg2l: M=0, N=0 quick return', function t() {

	const WORK = new Float64Array( 1 );
	const TAU = new Float64Array( 1 );
	const A = new Float64Array( 1 );
	const info = dorg2l( 0, 0, 0, A, 1, 6, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
});

test( 'dorg2l: 5x3, K=3 (verify orthogonality Q^T * Q = I)', function t() {
	let sum, i, j, k;

	const expected = outputs[ '5x3_orthogonal' ];
	const inp = inputs[ '5x3_ql' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const M = 5;
	const N = 3;
	const A = loadMatrix( inp.A, M, N, LDA );
	const info = dorg2l( M, N, 3, A, 1, LDA, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, M, N );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
	const QtQ = [];
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( k = 0; k < M; k++ ) {
				sum += A[ i * LDA + k ] * A[ j * LDA + k ];
			}
			QtQ.push( sum );
		}
	}
	assertArrayClose( QtQ, expected.QtQ, 1e-14, 'QtQ' );
});

test( 'dorg2l: 6x4, K=4 (larger matrix)', function t() {

	const expected = outputs[ '6x4_k4' ];
	const inp = inputs[ '6x4_ql' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const A = loadMatrix( inp.A, 6, 4, LDA );
	const info = dorg2l( 6, 4, 4, A, 1, LDA, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = extractMatrix( A, LDA, 6, 4 );
	assertArrayClose( out, expected.Q, 1e-14, 'Q' );
});

test( 'dorg2l: non-unit strides', function t() {
	let i, j;

	const inp = inputs[ '3x3_ql' ];
	const expected = outputs[ '3x3_k3' ];
	const WORK = new Float64Array( 4 );
	const strideA1 = 2;
	const strideA2 = strideA1 * 3;
	const A = new Float64Array( strideA2 * 3 );
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			A[ i * strideA1 + j * strideA2 ] = inp.A[ j * 3 + i ];
		}
	}
	const info = dorg2l( 3, 3, 3, A, strideA1, strideA2, 0, new Float64Array( inp.TAU ), 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'INFO' );
	const out = [];
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			out.push( A[ i * strideA1 + j * strideA2 ] );
		}
	}
	assertArrayClose( out, expected.Q, 1e-14, 'Q strided' );
});

test( 'dorg2l: non-zero offset', function t() {
	let i, j;

	const inp = inputs[ '3x3_ql' ];
	const expected = outputs[ '3x3_k3' ];
	const WORK = new Float64Array( 4 );
	const LDA = 6;
	const off = 5;
	const A = new Float64Array( off + LDA * 3 );
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			A[ off + j * LDA + i ] = inp.A[ j * 3 + i ];
		}
	}
	const TAU_arr = new Float64Array( 1 + 3 );
	TAU_arr[ 1 ] = inp.TAU[ 0 ];
	TAU_arr[ 2 ] = inp.TAU[ 1 ];
	TAU_arr[ 3 ] = inp.TAU[ 2 ];
	const info = dorg2l( 3, 3, 3, A, 1, LDA, off, TAU_arr, 1, 1, WORK, 1, 0 );
	assert.equal( info, 0, 'INFO' );
	const out = [];
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			out.push( A[ off + j * LDA + i ] );
		}
	}
	assertArrayClose( out, expected.Q, 1e-14, 'Q with offset' );
});
