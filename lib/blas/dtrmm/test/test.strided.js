/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtrmm from './../lib/strided.js';
import { fromHex, toHex } from './../../../../test/harness/exact.js';
const strided = dtrmm;

import left_upper_n from './fixtures/left_upper_n.json' with { type: 'json' };
import left_lower_n from './fixtures/left_lower_n.json' with { type: 'json' };
import left_upper_t from './fixtures/left_upper_t.json' with { type: 'json' };
import left_lower_t from './fixtures/left_lower_t.json' with { type: 'json' };
import right_upper_n from './fixtures/right_upper_n.json' with { type: 'json' };
import right_lower_n from './fixtures/right_lower_n.json' with { type: 'json' };
import right_upper_t from './fixtures/right_upper_t.json' with { type: 'json' };
import right_lower_t from './fixtures/right_lower_t.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import unit_diag from './fixtures/unit_diag.json' with { type: 'json' };
import alpha_two from './fixtures/alpha_two.json' with { type: 'json' };
import alpha_two_left_lower from './fixtures/alpha_two_left_lower.json' with { type: 'json' };
import alpha_two_right_upper from './fixtures/alpha_two_right_upper.json' with { type: 'json' };
import alpha_two_right_lower from './fixtures/alpha_two_right_lower.json' with { type: 'json' };
import alpha_two_right_upper_t from './fixtures/alpha_two_right_upper_t.json' with { type: 'json' };
import alpha_two_right_lower_t from './fixtures/alpha_two_right_lower_t.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };

const fixtures = {
	'left_upper_n': left_upper_n,
	'left_lower_n': left_lower_n,
	'left_upper_t': left_upper_t,
	'left_lower_t': left_lower_t
};

/**
* Asserts that doubles match a Fortran fixture's bit patterns bit for bit in every test mode (signed zeros included; any NaN matches any NaN): the reference's skips decide the sign of a zero, and this routine matches it.
*
* @private
* @param {Collection<number>} actual - actual values
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertBits( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( !( Number.isNaN( actual[ i ] ) && Number.isNaN( fromHex( expected[ i ] ) ) ) ) {
			assert.equal( toHex( actual[ i ] ), expected[ i ].toUpperCase(), msg + '[' + i + ']' );
		}
	}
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
	let relErr, i;
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		if ( !( relErr <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
		}
	}
}

/**
* SetupTriUpper3.
*
* @private
* @param {*} a - a
*/
function setupTriUpper3( a ) {
	// Upper tri 3x3 col-major LDA=3: [2 3 4; 0 5 6; 0 0 7]
	a[ 0 ] = 2; a[ 3 ] = 3; a[ 6 ] = 4;
	a[ 4 ] = 5; a[ 7 ] = 6;
	a[ 8 ] = 7;
}

/**
* SetupTriLower3.
*
* @private
* @param {*} a - a
*/
function setupTriLower3( a ) {
	// Lower tri 3x3 col-major LDA=3: [2 0 0; 3 5 0; 4 6 7]
	a[ 0 ] = 2; a[ 1 ] = 3; a[ 2 ] = 4;
	a[ 4 ] = 5; a[ 5 ] = 6;
	a[ 8 ] = 7;
}

/**
* SetupB3x2.
*
* @private
* @param {*} b - b
*/
function setupB3x2( b ) {
	b[ 0 ] = 1; b[ 1 ] = 2; b[ 2 ] = 3;
	b[ 3 ] = 4; b[ 4 ] = 5; b[ 5 ] = 6;
}

const cases = [
	{
		'name': 'left_upper_n',
		's': 'left',
		'u': 'upper',
		't': 'no-transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriUpper3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_lower_n',
		's': 'left',
		'u': 'lower',
		't': 'no-transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriLower3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_upper_t',
		's': 'left',
		'u': 'upper',
		't': 'transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriUpper3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_lower_t',
		's': 'left',
		'u': 'lower',
		't': 'transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriLower3,
		'aLda': 3
	} // eslint-disable-line max-len
];

cases.forEach( function forEach( c ) {
	test( 'dtrmm: ' + c.name, function t() {
		const tc = fixtures[ c.name ];
		const a = new Float64Array( 16 );
		const b = new Float64Array( 16 );
		c.aFn( a );
		setupB3x2( b );
		dtrmm( c.s, c.u, c.t, c.d, c.m, c.n, c.al, a, 1, c.aLda, 0, b, 1, 3, 0 );
		assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
	});
});

test( 'dtrmm: right upper N', function t() {

	const tc = right_upper_n;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 2 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'upper', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right lower N', function t() {

	const tc = right_lower_n;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 1 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'lower', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right upper T', function t() {

	const tc = right_upper_t;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 2 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'upper', 'transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right lower T', function t() {

	const tc = right_lower_t;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 1 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'lower', 'transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: alpha=0', function t() {

	const tc = alpha_zero;
	const a = new Float64Array( 16 );
	setupTriUpper3( a );
	const b = new Float64Array( 16 );
	setupB3x2( b );
	dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, 0.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: alpha=0 sets B to zero and writes nothing outside it', function t() {
	const tc = alpha_zero;
	const a = new Float64Array( 16 );
	const b = new Float64Array( 20 ).fill( 99.0 );
	const ld = 4;
	let i;
	let j;
	setupTriUpper3( a );
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			b[ 1 + i + ( ld * j ) ] = ( 3 * j ) + i + 1;
		}
	}
	// B is 3x2 at offset 1 with a leading dimension of 4: padding on every side.
	dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, 0.0, a, 1, 3, 0, b, 1, ld, 1 ); // eslint-disable-line max-len
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			assert.strictEqual( b[ 1 + i + ( ld * j ) ], tc.b[ i + ( 3 * j ) ], 'B(' + i + ',' + j + ')' );
			b[ 1 + i + ( ld * j ) ] = 99.0;
		}
	}
	for ( i = 0; i < b.length; i++ ) {
		assert.strictEqual( b[ i ], 99.0, 'untouched entry ' + i );
	}
});

test( 'dtrmm: M=0 quick return', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( [ 99 ] );
	dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, 1.0, a, 1, 1, 0, b, 1, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, m_zero.b.length ), m_zero.b, 0.0, 'B' ); // eslint-disable-line max-len
});

/**
* Sets up the 2x2 upper triangle [2 3; 0 5] (column-major, LDA=2).
*
* @private
* @param {Float64Array} a - output array
*/
function setupTriUpper2( a ) {
	a[ 0 ] = 2; a[ 2 ] = 3; a[ 3 ] = 5;
}

/**
* Sets up the 2x2 lower triangle [2 0; 3 5] (column-major, LDA=2).
*
* @private
* @param {Float64Array} a - output array
*/
function setupTriLower2( a ) {
	a[ 0 ] = 2; a[ 1 ] = 3; a[ 3 ] = 5;
}

// Fortran tests 12-17 (alpha = 2), with the inputs test_dtrmm.f90 passes.
const ALPHA_TWO_CASES = [
	[ alpha_two, 'left', 'upper', 'no-transpose', setupTriUpper3, 3 ],
	[ alpha_two_left_lower, 'left', 'lower', 'no-transpose', setupTriLower3, 3 ],
	[ alpha_two_right_upper, 'right', 'upper', 'no-transpose', setupTriUpper2, 2 ],
	[ alpha_two_right_lower, 'right', 'lower', 'no-transpose', setupTriLower2, 2 ],
	[ alpha_two_right_upper_t, 'right', 'upper', 'transpose', setupTriUpper2, 2 ],
	[ alpha_two_right_lower_t, 'right', 'lower', 'transpose', setupTriLower2, 2 ]
];

ALPHA_TWO_CASES.forEach( function forEach( c ) {
	const tc = c[ 0 ];
	test( 'dtrmm: ' + tc.name, function t() {
		const a = new Float64Array( 16 );
		const b = new Float64Array( 16 );
		c[ 4 ]( a );
		setupB3x2( b );
		dtrmm( c[ 1 ], c[ 2 ], c[ 3 ], 'non-unit', 3, 2, 2.0, a, 1, c[ 5 ], 0, b, 1, 3, 0 ); // eslint-disable-line max-len
		assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
	});
});

test( 'dtrmm: unit diag', function t() {

	const tc = unit_diag;
	const a = new Float64Array( 16 );
	a[ 0 ] = 99;
	a[ 3 ] = 3;
	a[ 6 ] = 4;
	a[ 4 ] = 99;
	a[ 7 ] = 6;
	a[ 8 ] = 99;
	const b = new Float64Array( 16 );
	setupB3x2( b );
	dtrmm( 'left', 'upper', 'no-transpose', 'unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 0.0, 'B' ); // eslint-disable-line max-len
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid side', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'invalid', 'upper', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid uplo', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'invalid', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid transa', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'invalid', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'invalid', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws RangeError for negative M', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', -1, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, -1, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// TILED-PATH TESTS //

/**
* Returns op(A)[r][c] for a triangular matrix, honoring the stored triangle and unit diagonal.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of first dimension
* @param {integer} sa2 - stride of second dimension
* @param {NonNegativeInteger} r - row index of op(A)
* @param {NonNegativeInteger} c - column index of op(A)
* @returns {number} op(A)[r][c]
*/
function entA( uplo, transa, diag, A, sa1, sa2, r, c ) {
	let rr, cc;
	if ( transa === 'no-transpose' ) {
		rr = r;
		cc = c;
	} else {
		rr = c;
		cc = r;
	}
	if ( rr === cc ) {
		return ( diag === 'unit' ) ? 1.0 : A[ ( rr * sa1 ) + ( cc * sa2 ) ];
	}
	if ( ( uplo === 'upper' && rr < cc ) || ( uplo === 'lower' && rr > cc ) ) {
		return A[ ( rr * sa1 ) + ( cc * sa2 ) ];
	}
	return 0.0;
}

/**
* Naive reference dtrmm: B := alpha*op(A)*B or B := alpha*B*op(A), in-place.
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of first dimension of A
* @param {integer} sa2 - stride of second dimension of A
* @param {Float64Array} B - matrix, modified in-place
* @param {integer} sb1 - stride of first dimension of B
* @param {integer} sb2 - stride of second dimension of B
* @returns {Float64Array} B
*/
function naiveTrmm( side, uplo, transa, diag, M, N, alpha, A, sa1, sa2, B, sb1, sb2 ) { // eslint-disable-line max-params
	let sum, i, j, l;
	const Bold = [];
	for ( i = 0; i < M; i++ ) {
		Bold.push( [] );
		for ( j = 0; j < N; j++ ) {
			Bold[ i ].push( B[ ( i * sb1 ) + ( j * sb2 ) ] );
		}
	}
	const K = ( side === 'left' ) ? M : N;
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( l = 0; l < K; l++ ) {
				if ( side === 'left' ) {
					sum += entA( uplo, transa, diag, A, sa1, sa2, i, l ) * Bold[ l ][ j ];
				} else {
					sum += Bold[ i ][ l ] * entA( uplo, transa, diag, A, sa1, sa2, l, j );
				}
			}
			B[ ( i * sb1 ) + ( j * sb2 ) ] = alpha * sum;
		}
	}
	return B;
}

test( 'strided: tiled main paths + remainders (9x7 and 12x12, all side/uplo/transa/diag combos, both layouts)', function t() {
	let expected, stored, transa, layout, side, uplo, diag, Bact, msg, sa1, sa2;
	let sb1, sb2, sh, cs, A, M, N, K, i, r, c;
	const shapes = [ [ 9, 7 ], [ 12, 12 ] ];
	for ( sh = 0; sh < shapes.length; sh++ ) {
		M = shapes[ sh ][ 0 ];
		N = shapes[ sh ][ 1 ];
		for ( cs = 0; cs < 32; cs++ ) {
			side = ( cs & 1 ) ? 'right' : 'left';
			uplo = ( cs & 2 ) ? 'lower' : 'upper';
			transa = ( cs & 4 ) ? 'transpose' : 'no-transpose';
			diag = ( cs & 8 ) ? 'unit' : 'non-unit';
			layout = ( cs & 16 ) ? 'row' : 'col';
			K = ( side === 'left' ) ? M : N;
			sa1 = ( layout === 'col' ) ? 1 : K;
			sa2 = ( layout === 'col' ) ? K : 1;
			sb1 = ( layout === 'col' ) ? 1 : N;
			sb2 = ( layout === 'col' ) ? M : 1;
			// Poison the unstored triangle (and the diagonal for `diag` = 'unit') with NaN so any illegal read of A fails loudly:
			A = new Float64Array( K * K );
			for ( r = 0; r < K; r++ ) {
				for ( c = 0; c < K; c++ ) {
					stored = ( uplo === 'upper' ) ? ( r <= c ) : ( r >= c );
					if ( r === c ) {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = ( diag === 'unit' ) ? NaN : 2.0 + Math.sin( r + 1.0 );
					} else if ( stored ) {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = Math.sin( ( r * K ) + c + 1.0 ) / K;
					} else {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = NaN;
					}
				}
			}
			Bact = new Float64Array( M * N );
			for ( i = 0; i < M * N; i++ ) {
				Bact[ i ] = Math.cos( i + 0.5 );
			}
			expected = naiveTrmm( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, new Float64Array( Bact ), sb1, sb2 );
			strided( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, 0, Bact, sb1, sb2, 0 );
			msg = M + 'x' + N + ' ' + side + '/' + uplo + '/' + transa + '/' + diag + '/' + layout + ' B';
			assertArrayClose( Bact, expected, 1e-12, msg );
		}
	}
});

test( 'strided: empty matrices (M=0 or N=0) leave B untouched', function t() {
	let i;
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	for ( i = 0; i < b.length; i++ ) {
		b[ i ] = i + 1.0;
	}
	const expected = Array.prototype.slice.call( b );
	strided( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, 0, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b ), expected, 0.0, 'B' );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips an update whose multiplier is zero (`IF (B(K,J).NE.ZERO)`
// on the left with no transpose, `IF (A(K,J).NE.ZERO)` on the right). A call
// whose A holds an Inf or NaN (or a zero diagonal, or whose B holds one next to
// a zero in A) runs the reference order with those skips, so it must match the
// Fortran fixtures bit for bit, signed zeros included. The b_inf left cases run
// the tiled path, which sums in the reference's order (ticket 0133) and
// recomputes a zero result with the skips: bit for bit too.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_RE = /^(nonfinite|zero_diag|b_inf|alpha_inf|a_inf)_(left|right)_(upper|lower)_([nt])_([nu])$/;
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return ZS_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

// [ strideX1, strideX2, offsetX ] for a 5x5 matrix in a 27-element buffer:
const ZS_LAYOUTS = [
	[ 1, 5, 0 ],
	[ 5, 1, 0 ],
	[ -1, -5, 26 ],
	[ -5, 1, 22 ]
];

/**
* Returns the 5x5 A and B (column-major) of the Fortran zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function zsMatrices( kind ) {
	const A = new Float64Array( 25 );
	const B = new Float64Array([
		0, -0, 0, 0, -0,
		1, -0, 0, 0, 0,
		-0, 2, 0, 1, 0,
		3, -1, 0.5, 2, -4,
		0, 0, -0, 0, 1
	]);
	const strict = [
		[ 0, 1, 0 ], [ 0, 2, 1.25 ], [ 0, 3, 1.5 ], [ 0, 4, -2 ],
		[ 1, 2, 0.25 ], [ 1, 3, 0 ], [ 1, 4, -0.75 ], [ 2, 3, 3 ],
		[ 2, 4, -0.5 ], [ 3, 4, 0 ]
	];
	let v;
	let k;
	for ( k = 0; k < strict.length; k++ ) {
		v = strict[ k ][ 2 ];
		if ( kind === 'nonfinite' && k === 1 ) {
			v = Infinity;
		} else if ( kind === 'nonfinite' && k === 6 ) {
			v = NaN;
		} else if ( kind === 'a_inf' && k === 3 ) {
			// The far corner of the strict triangle: the last entry a scan of A reads along a row or a column.
			v = Infinity;
		}
		A[ strict[ k ][ 0 ] + ( 5 * strict[ k ][ 1 ] ) ] = v;
		A[ strict[ k ][ 1 ] + ( 5 * strict[ k ][ 0 ] ) ] = v;
	}
	A[ 0 ] = 2;
	A[ 6 ] = ( kind === 'zero_diag' ) ? 0 : -1;
	A[ 12 ] = 4;
	A[ 18 ] = ( kind === 'zero_diag' ) ? 0 : 0.5;
	A[ 24 ] = -3;
	if ( kind === 'b_inf' ) {
		B[ 17 ] = Infinity;
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Copies a column-major 5x5 matrix into a NaN-poisoned 27-element buffer.
*
* @private
* @param {Float64Array} src - column-major source
* @param {Array} layout - strides and offset
* @param {Function} keep - predicate on (row, column): copy the entry, else poison it
* @returns {Float64Array} buffer
*/
function zsPlace( src, layout, keep ) {
	const out = new Float64Array( 27 ).fill( NaN );
	let i;
	let j;
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			if ( keep( i, j ) ) {
				out[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = src[ i + ( 5 * j ) ];
			}
		}
	}
	return out;
}

/**
* Returns the alpha of a Fortran zero-skip case.
*
* @private
* @param {string} kind - case kind
* @param {string} diag - diagonal type
* @returns {number} alpha
*/
function zsAlpha( kind, diag ) {
	if ( kind === 'alpha_inf' ) {
		return Infinity;
	}
	return ( diag === 'unit' ) ? -2.0 : 1.0;
}

test( 'dtrmm: zero skips with non-finite values match the reference (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layout;
	let upper;
	let diag;
	let side;
	let out;
	let tc;
	let mt;
	let m;
	let A;
	let B;
	let M;
	let N;
	let i;
	let j;
	const failed = [];
	assert.ok( ZS_CASES.length >= 40, 'loaded the zero-skip fixtures' );
	for ( tc of ZS_CASES ) {
		m = ZS_RE.exec( tc.name );
		side = m[ 2 ];
		upper = ( m[ 3 ] === 'upper' );
		diag = ( m[ 5 ] === 'u' ) ? 'unit' : 'non-unit';
		M = ( side === 'left' ) ? 5 : 4;
		N = ( side === 'left' ) ? 4 : 5;
		mt = zsMatrices( m[ 1 ] );
		for ( layout of ZS_LAYOUTS ) {
			// Poison what the routine must not read: the other triangle, and the diagonal when unit.
			A = zsPlace( mt.A, layout, function keepA( r, c ) {
				if ( r === c ) {
					return diag === 'non-unit';
				}
				return ( upper ) ? ( r < c ) : ( r > c );
			});
			B = zsPlace( mt.B, layout, function keepB() {
				return true;
			});
			strided( side, m[ 3 ], flags[ m[ 4 ] ], diag, M, N, zsAlpha( m[ 1 ], diag ), A, layout[ 0 ], layout[ 1 ], layout[ 2 ], B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
			out = new Float64Array( 25 );
			for ( j = 0; j < 5; j++ ) {
				for ( i = 0; i < 5; i++ ) {
					out[ i + ( 5 * j ) ] = B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ];
				}
			}
			try {
				assertBits( out, tc.B, tc.name );
			} catch ( err ) {
				failed.push( tc.name + ' (layout ' + layout.join( ',' ) + '): ' + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every zero-skip case matches' );
});

// A finite B on the right side with zeros in A's strict triangle (the
// reference skips those updates, `IF (A(K,J).NE.ZERO)`) runs the tiled path:
// the reference's bits (ticket 0133), the same in every storage
// layout, whatever is stored outside B (NaN or finite padding). M = 3 is one
// short of a 4-row block, so a scan that read past a column would see the
// padding.

const FB_RE = /^finite_b_right_(upper|lower)_([nt])_([nu])$/;
const FB_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return FB_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

// [ strideB1, strideB2, offsetB ] for a 3x5 B in a 64-element buffer, every one with room to spare around B:
const FB_LAYOUTS = [
	[ 1, 5, 10 ],
	[ 7, 1, 10 ],
	[ -1, -5, 32 ],
	[ -7, 1, 24 ]
];

test( 'dtrmm: right side, finite B, zeros in A: tiled path, layout- and padding-invariant (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layout;
	let first;
	let upper;
	let alpha;
	let diag;
	let out;
	let pad;
	let tc;
	let mt;
	let m;
	let A;
	let B;
	let i;
	let j;
	assert.equal( FB_CASES.length, 8, 'loaded the finite_b fixtures' );
	mt = zsMatrices( 'finite_b' );
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			mt.B[ i + ( 5 * j ) ] = ( ( 7 * ( i + 1 ) ) + ( 3 * ( j + 1 ) ) ) / ( 9 + i + j + 2 );
		}
	}
	mt.B[ 1 ] = -0.0;
	mt.B[ 10 ] = -0.0;
	for ( tc of FB_CASES ) {
		m = FB_RE.exec( tc.name );
		upper = ( m[ 1 ] === 'upper' );
		diag = ( m[ 3 ] === 'u' ) ? 'unit' : 'non-unit';
		alpha = ( diag === 'unit' ) ? -2.0 : 1.0;
		first = null;
		A = zsPlace( mt.A, [ 1, 5, 0 ], function keepA( r, c ) {
			if ( r === c ) {
				return diag === 'non-unit';
			}
			return ( upper ) ? ( r < c ) : ( r > c );
		});
		for ( layout of FB_LAYOUTS ) {
			for ( pad of [ NaN, 7.5 ] ) {
				B = new Float64Array( 64 ).fill( pad );
				for ( j = 0; j < 5; j++ ) {
					for ( i = 0; i < 3; i++ ) {
						B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = mt.B[ i + ( 5 * j ) ];
					}
				}
				strided( 'right', m[ 1 ], flags[ m[ 2 ] ], diag, 3, 5, alpha, A, 1, 5, 0, B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
				out = new Float64Array( 25 );
				for ( j = 0; j < 5; j++ ) {
					for ( i = 0; i < 5; i++ ) {
						out[ i + ( 5 * j ) ] = ( i < 3 ) ? B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] : mt.B[ i + ( 5 * j ) ];
					}
				}
				assertBits( out, tc.B, tc.name + ' (layout ' + layout.join( ',' ) + ', pad ' + pad + ')' );
				if ( first === null ) {
					first = out;
				} else {
					for ( i = 0; i < 25; i++ ) {
						assert.ok( Object.is( out[ i ], first[ i ] ), tc.name + ' (layout ' + layout.join( ',' ) + ', pad ' + pad + ')[' + i + ']: ' + out[ i ] + ' differs from ' + first[ i ] );
					}
				}
			}
		}
	}
});


// REFERENCE ORDER (ticket 0133) //

// Each entry of B is the reference's left-to-right sum from the diagonal term outward, with alpha where the reference puts it (on B for the left side without transpose, on the sum for the left side with transpose, on A for the right side). The Fortran refOrder_* cases (test_dtrmm.f90) use mixed magnitudes and near-cancelling data, so any other order or association shows in the last bits, and two classes whose results are often zero, whose sign the reference's zero skips decide: small integers that are mostly signed zeros (alpha = -1), and entries of +-2^-1074 with alpha = 0.5, where alpha times a nonzero entry rounds to a zero the reference does not skip; every side, uplo, transa and diag, with a triangle of order 11 (two 4-row tiles and three remainder rows) and the other dimension 6 (one 4-wide block and two edge columns); the *17 cases repeat the two zero classes for the left side without a transpose at order 17, where B is scaled by alpha in place before the tiles. Every layout of the same logical problem must give the reference's bits. Entries the call must not read are NaN.

const RO_RE = /^refOrder_([lr])_([ul])_([nt])_([nu])_(mixed|cancel|zeros|tiny)(17)?$/;
const RO_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^reforder_[lr]_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

/**
* Copies a column-major matrix of hex bit patterns into a NaN-filled buffer with the given strides and offset.
*
* @private
* @param {Array<string>} hex - column-major entries
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {Array} layout - `[ stride1, stride2, offset ]`
* @returns {Float64Array} buffer
*/
function roPlace( hex, rows, cols, layout ) {
	const size = 1 + layout[ 2 ] + ( ( rows - 1 ) * Math.abs( layout[ 0 ] ) ) + ( ( cols - 1 ) * Math.abs( layout[ 1 ] ) ) + 3;
	const out = new Float64Array( size ).fill( NaN );
	let i;
	let j;
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			out[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = fromHex( hex[ i + ( rows * j ) ] );
		}
	}
	return out;
}

/**
* Returns a strided matrix as a column-major array.
*
* @private
* @param {Float64Array} X - buffer
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {Array} layout - `[ stride1, stride2, offset ]`
* @returns {Float64Array} column-major entries
*/
function roExtract( X, rows, cols, layout ) {
	const out = new Float64Array( rows * cols );
	let i;
	let j;
	for ( j = 0; j < cols; j++ ) {
		for ( i = 0; i < rows; i++ ) {
			out[ i + ( rows * j ) ] = X[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ];
		}
	}
	return out;
}

/**
* Returns the layouts of a `rows`-by-`cols` matrix: column-major, row-major, a general one with padding and an offset, and both reversed.
*
* @private
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @returns {Array<Array>} layouts `[ stride1, stride2, offset ]`
*/
function roLayouts( rows, cols ) {
	return [
		[ 1, rows, 0 ],
		[ cols, 1, 0 ],
		[ 2, ( 2 * rows ) + 3, 5 ],
		[ -1, -rows, ( rows * cols ) - 1 ],
		[ -cols, 1, ( rows - 1 ) * cols ]
	];
}

test( 'strided: results match the reference bit for bit in every layout (ticket 0133)', function t() {
	const flags = {
		'l': 'left',
		'r': 'right',
		'u': 'upper',
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layoutsA;
	let layoutsB;
	let alpha;
	let diag;
	let uplo;
	let msg;
	let tc;
	let la;
	let lb;
	let m;
	let A;
	let B;
	let K;
	let M;
	let N;
	let i;
	let j;
	let k;
	assert.equal( RO_CASES.length, 72, 'case count' );
	for ( k = 0; k < RO_CASES.length; k++ ) {
		tc = RO_CASES[ k ];
		m = RO_RE.exec( tc.name );
		uplo = ( m[ 2 ] === 'u' ) ? 'upper' : 'lower';
		diag = ( m[ 4 ] === 'u' ) ? 'unit' : 'non-unit';
		M = tc.M;
		N = tc.N;
		K = ( m[ 1 ] === 'l' ) ? M : N;
		alpha = fromHex( tc.alpha[ 0 ] );
		layoutsA = roLayouts( K, K );
		layoutsB = roLayouts( M, N );
		for ( i = 0; i < layoutsA.length; i++ ) {
			la = layoutsA[ i ];

			// Pair each layout of A with the same layout of B and with the next one:
			for ( j = i; j <= i + 1; j++ ) {
				lb = layoutsB[ j % layoutsB.length ];
				A = roPlace( tc.A, K, K, la );
				B = roPlace( tc.B0, M, N, lb );
				strided( flags[ m[ 1 ] ], uplo, flags[ m[ 3 ] ], diag, M, N, alpha, A, la[ 0 ], la[ 1 ], la[ 2 ], B, lb[ 0 ], lb[ 1 ], lb[ 2 ] ); // eslint-disable-line max-len
				msg = tc.name + ' A ' + la.join( ',' ) + ' B ' + lb.join( ',' );
				assertBits( roExtract( B, M, N, lb ), tc.B, msg );
			}
		}
	}
});

// The right side forms alpha*A for a 4-row tile in a fixed strip of 4096 entries; a longer tile multiplies by alpha in the loop instead. The refOrder_big_* cases (order 4105, M = 5, alpha = 0.7) reach both, on an effective upper triangle and on an effective lower one summed in both directions. A and B come from integer formulas the Fortran repeats exactly (one correctly rounded division and a power of two per entry).

const RO_BIG = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^reforder_big_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

test( 'strided: a triangle longer than the strip matches the reference bit for bit (ticket 0133)', function t() {
	const N = 4105;
	const M = 5;
	let layout;
	let upper;
	let msg;
	let tc;
	let A;
	let B;
	let i;
	let j;
	let k;
	assert.equal( RO_BIG.length, 3, 'case count' );
	for ( k = 0; k < RO_BIG.length; k++ ) {
		tc = RO_BIG[ k ];
		upper = ( tc.name.charAt( 15 ) === 'u' );
		for ( layout of [ 'col', 'row' ] ) {
			A = new Float64Array( N * N );
			for ( j = 1; j <= N; j++ ) {
				for ( i = 1; i <= N; i++ ) {
					A[ ( layout === 'col' ) ? ( i - 1 ) + ( N * ( j - 1 ) ) : ( N * ( i - 1 ) ) + ( j - 1 ) ] = ( ( upper && i > j ) || ( !upper && i < j ) ) ? NaN : ( ( ( ( ( 37 * i ) + ( 91 * j ) ) % 1001 ) - 500 ) / ( ( ( ( 13 * i ) + ( 7 * j ) ) % 97 ) + 1 ) ) * Math.pow( 2, ( ( i + ( 3 * j ) ) % 17 ) - 8 ); // eslint-disable-line max-len
				}
			}
			B = new Float64Array( M * N );
			for ( j = 1; j <= N; j++ ) {
				for ( i = 1; i <= M; i++ ) {
					B[ ( layout === 'col' ) ? ( i - 1 ) + ( M * ( j - 1 ) ) : ( N * ( i - 1 ) ) + ( j - 1 ) ] = ( ( ( ( ( 11 * i ) + ( 29 * j ) ) % 503 ) - 251 ) / ( ( ( ( 5 * i ) + ( 17 * j ) ) % 89 ) + 3 ) ) * Math.pow( 2, ( ( ( 2 * i ) + j ) % 21 ) - 10 ); // eslint-disable-line max-len
				}
			}
			if ( layout === 'col' ) {
				strided( 'right', ( upper ) ? 'upper' : 'lower', ( tc.name.charAt( 17 ) === 't' ) ? 'transpose' : 'no-transpose', 'non-unit', M, N, 0.7, A, 1, N, 0, B, 1, M, 0 ); // eslint-disable-line max-len
			} else {
				strided( 'right', ( upper ) ? 'upper' : 'lower', ( tc.name.charAt( 17 ) === 't' ) ? 'transpose' : 'no-transpose', 'non-unit', M, N, 0.7, A, N, 1, 0, B, N, 1, 0 ); // eslint-disable-line max-len
			}
			msg = tc.name + ' ' + layout;
			assertBits( roExtract( B, M, N, ( layout === 'col' ) ? [ 1, M, 0 ] : [ N, 1, 0 ] ), tc.B, msg );
		}
	}
});

// On the left without a transpose, from order 128 B is scaled by alpha in place before the tiles. The refOrder_pre_* cases (order 130, N = 10, alpha in {0.5, -0.5, -1}) hold mostly signed zeros and small integers, so many results are zeros whose sign the reference's skips decide, and column 6 holds +-2^-1074, whose product with alpha = +-0.5 underflows to a zero the reference does not skip (that column and the four after it take the reference's loops). A and B come from integer formulas the Fortran repeats exactly.

const RO_PRE = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^reforder_pre_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

test( 'strided: the left side with B scaled in place matches the reference bit for bit, signed zeros included (ticket 0133)', function t() {
	const M = 130;
	const N = 10;
	let layout;
	let upper;
	let alpha;
	let diag;
	let msg;
	let tc;
	let lb;
	let A;
	let B;
	let s;
	let i;
	let j;
	let k;
	assert.equal( RO_PRE.length, 12, 'case count' );
	for ( k = 0; k < RO_PRE.length; k++ ) {
		tc = RO_PRE[ k ];
		upper = ( tc.name.charAt( 13 ) === 'u' );
		diag = ( tc.name.charAt( 15 ) === 'u' ) ? 'unit' : 'non-unit';
		alpha = { 'p': 0.5, 'm': -0.5, 'n': -1.0 }[ tc.name.charAt( 17 ) ];
		for ( layout of [ 'col', 'row' ] ) {
			A = new Float64Array( M * M );
			for ( j = 1; j <= M; j++ ) {
				for ( i = 1; i <= M; i++ ) {
					s = 1 - ( 2 * ( ( i + ( 2 * j ) ) % 2 ) );
					if ( ( upper && i > j ) || ( !upper && i < j ) || ( i === j && diag === 'unit' ) ) {
						A[ ( layout === 'col' ) ? ( i - 1 ) + ( M * ( j - 1 ) ) : ( M * ( i - 1 ) ) + ( j - 1 ) ] = NaN;
					} else {
						A[ ( layout === 'col' ) ? ( i - 1 ) + ( M * ( j - 1 ) ) : ( M * ( i - 1 ) ) + ( j - 1 ) ] = ( ( ( 3 * i ) + ( 5 * j ) ) % 4 === 0 ) ? ( ( i + j ) % 5 ) - 2 : s * 0.0; // eslint-disable-line max-len
					}
				}
			}
			B = new Float64Array( M * N );
			for ( j = 1; j <= N; j++ ) {
				for ( i = 1; i <= M; i++ ) {
					s = 1 - ( 2 * ( ( i + j ) % 2 ) );
					if ( j === 6 && i % 7 === 3 ) {
						s *= Math.pow( 2, -1074 );
					} else if ( ( ( 2 * i ) + j ) % 3 !== 0 ) {
						s *= 0.0;
					}
					B[ ( layout === 'col' ) ? ( i - 1 ) + ( M * ( j - 1 ) ) : ( N * ( i - 1 ) ) + ( j - 1 ) ] = s;
				}
			}
			lb = ( layout === 'col' ) ? [ 1, M, 0 ] : [ N, 1, 0 ];
			if ( layout === 'col' ) {
				strided( 'left', ( upper ) ? 'upper' : 'lower', 'no-transpose', diag, M, N, alpha, A, 1, M, 0, B, 1, M, 0 ); // eslint-disable-line max-len
			} else {
				strided( 'left', ( upper ) ? 'upper' : 'lower', 'no-transpose', diag, M, N, alpha, A, M, 1, 0, B, N, 1, 0 ); // eslint-disable-line max-len
			}
			msg = tc.name + ' ' + layout;
			assertBits( roExtract( B, M, N, lb ), tc.B, msg );
		}
	}
});
