/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemmtr from './../lib/strided.js';


// FIXTURES //

const fixtureURL = new URL( '../../../../test/fixtures/zgemmtr.jsonl', import.meta.url );
const cases = readFileSync( fixtureURL, 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
});
const byName = {};
cases.forEach( function each( c ) {
	byName[ c.name ] = c;
});


// VARIABLES //

const UPLO = {
	'U': 'upper',
	'L': 'lower'
};
const TRANS = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};
const ALPHA = new Complex128( 0.5, -1.5 );
const BETAS = [ new Complex128( 0.0, 0.0 ), new Complex128( 1.0, 0.0 ), new Complex128( 0.3, -0.7 ) ];
const ZERO = new Complex128( 0.0, 0.0 );

// Arguments of the cases test_zgemmtr.f90 does not generate in its loop:
const EXTRA = {
	'U_CT_k_gt_n': [ 'U', 'C', 'T', 2, 4, ALPHA, BETAS[ 2 ] ],
	'L_NC_k_gt_n': [ 'L', 'N', 'C', 2, 4, ALPHA, BETAS[ 2 ] ],
	'U_alpha0_beta0': [ 'U', 'N', 'N', 3, 2, ZERO, BETAS[ 0 ] ],
	'L_alpha0_beta0': [ 'L', 'N', 'N', 3, 2, ZERO, BETAS[ 0 ] ],
	'U_alpha0_betaz': [ 'U', 'T', 'C', 3, 2, ZERO, BETAS[ 2 ] ],
	'L_alpha0_betaz': [ 'L', 'C', 'N', 3, 2, ZERO, BETAS[ 2 ] ],
	'L_alpha0_beta1': [ 'L', 'N', 'N', 3, 2, ZERO, BETAS[ 1 ] ],
	'U_NN_k0': [ 'U', 'N', 'N', 3, 0, ALPHA, BETAS[ 2 ] ],
	'L_CT_k0': [ 'L', 'C', 'T', 3, 0, ALPHA, BETAS[ 2 ] ],
	'U_TN_k0_beta0': [ 'U', 'T', 'N', 3, 0, ALPHA, BETAS[ 0 ] ],
	'n0': [ 'U', 'N', 'N', 0, 2, ALPHA, BETAS[ 2 ] ],
	'L_CC_n1': [ 'L', 'C', 'C', 1, 3, ALPHA, BETAS[ 2 ] ]
};


// FUNCTIONS //

/**
* Returns the arguments of a fixture case.
*
* @private
* @param {string} name - case name
* @returns {Object} arguments
*/
function argsOf( name ) {
	let a;
	if ( EXTRA[ name ] ) {
		a = EXTRA[ name ];
	} else {
		// Loop cases are named `<uplo>_<transa><transb>_beta<1|2|3>` with N = 3, K = 2:
		a = [ name[ 0 ], name[ 2 ], name[ 3 ], 3, 2, ALPHA, BETAS[ Number( name[ name.length - 1 ] ) - 1 ] ];
	}
	return {
		'uplo': UPLO[ a[ 0 ] ],
		'transa': TRANS[ a[ 1 ] ],
		'transb': TRANS[ a[ 2 ] ],
		'N': a[ 3 ],
		'K': a[ 4 ],
		'alpha': a[ 5 ],
		'beta': a[ 6 ]
	};
}

/**
* Asserts that two arrays agree to a relative tolerance (NaN fails).
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, msg ) {
	let err;
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		err = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		assert.ok( err <= 1e-14, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Copies a column-major packed matrix (interleaved doubles) into strided storage.
*
* @private
* @param {Array<number>} packed - column-major interleaved values
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {Object} layout - `{ s1, s2, offset, length }` in complex elements
* @param {number} fill - value for unused slots
* @returns {Complex128Array} storage
*/
function store( packed, m, n, layout, fill ) {
	const X = new Complex128Array( layout.length );
	const v = reinterpret( X, 0 );
	let p;
	let i;
	let j;
	v.fill( fill );
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			p = 2 * ( layout.offset + ( i * layout.s1 ) + ( j * layout.s2 ) );
			v[ p ] = packed[ 2 * ( i + ( j * m ) ) ];
			v[ p + 1 ] = packed[ ( 2 * ( i + ( j * m ) ) ) + 1 ];
		}
	}
	return X;
}

/**
* Reads strided storage back into a column-major packed array.
*
* @private
* @param {Complex128Array} X - storage
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {Object} layout - `{ s1, s2, offset }` in complex elements
* @returns {Array<number>} packed values
*/
function load( X, m, n, layout ) {
	const v = reinterpret( X, 0 );
	const out = [];
	let p;
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			p = 2 * ( layout.offset + ( i * layout.s1 ) + ( j * layout.s2 ) );
			out.push( v[ p ], v[ p + 1 ] );
		}
	}
	return out;
}

/**
* Asserts that every slot of C's storage outside the N-by-N matrix still holds the fill value.
*
* @private
* @param {Complex128Array} C - storage
* @param {NonNegativeInteger} N - order of C
* @param {Object} layout - `{ s1, s2, offset }` in complex elements
* @param {number} fill - fill value
* @param {string} msg - message
*/
function assertPaddingUntouched( C, N, layout, fill, msg ) {
	const v = reinterpret( C, 0 );
	const inside = {};
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			inside[ layout.offset + ( i * layout.s1 ) + ( j * layout.s2 ) ] = true;
		}
	}
	for ( i = 0; i < v.length / 2; i++ ) {
		if ( !inside[ i ] ) {
			assert.ok( Object.is( v[ 2 * i ], fill ) && Object.is( v[ ( 2 * i ) + 1 ], fill ), msg + ': storage slot ' + i + ' outside C was written' );
		}
	}
}

/**
* Returns a storage layout for an m-by-n matrix.
*
* @private
* @param {string} kind - `'col'` (contiguous column-major), `'row'` (row-major, padded, offset), or `'neg'` (negative strides, offset)
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @returns {Object} layout
*/
function layoutOf( kind, m, n ) {
	const mm = Math.max( m, 1 );
	const nn = Math.max( n, 1 );
	if ( kind === 'row' ) {
		return { 's1': nn + 2, 's2': 1, 'offset': 3, 'length': 3 + ( mm * ( nn + 2 ) ) };
	}
	if ( kind === 'neg' ) {
		// Column stride -1, row stride -(n+1): element (0,0) is at the end.
		return { 's1': -( nn + 1 ), 's2': -1, 'offset': 2 + ( ( mm - 1 ) * ( nn + 1 ) ) + ( nn - 1 ), 'length': 4 + ( mm * ( nn + 1 ) ) };
	}
	return { 's1': 1, 's2': mm, 'offset': 0, 'length': mm * nn };
}

/**
* Runs a fixture case with the given storage layout and returns C (packed).
*
* @private
* @param {Object} tc - fixture case
* @param {string} kind - layout kind
* @param {number} fill - value of unused slots of A, B and C
* @returns {Array<number>} C after the call (packed column-major)
*/
function run( tc, kind, fill ) {
	const a = argsOf( tc.name );
	const ra = ( a.transa === 'no-transpose' ) ? a.N : a.K;
	const ca = ( a.transa === 'no-transpose' ) ? a.K : a.N;
	const rb = ( a.transb === 'no-transpose' ) ? a.K : a.N;
	const cb = ( a.transb === 'no-transpose' ) ? a.N : a.K;
	const la = layoutOf( kind, ra, ca );
	const lb = layoutOf( kind, rb, cb );
	const lc = layoutOf( kind, a.N, a.N );
	const A = store( tc.A, ra, ca, la, fill );
	const B = store( tc.B, rb, cb, lb, fill );
	const C = store( tc.C0, a.N, a.N, lc, fill );
	const out = zgemmtr( a.uplo, a.transa, a.transb, a.N, a.K, a.alpha, A, la.s1, la.s2, la.offset, B, lb.s1, lb.s2, lb.offset, a.beta, C, lc.s1, lc.s2, lc.offset );
	assert.strictEqual( out, C, 'returns C' );
	assertPaddingUntouched( C, a.N, lc, fill, tc.name );
	return load( C, a.N, a.N, lc );
}


// TESTS //

test( 'zgemmtr is a function', function t() {
	assert.strictEqual( typeof zgemmtr, 'function', 'is a function' );
});

test( 'the fixture has every uplo x transa x transb x beta combination', function t() {
	let count = 0;
	cases.forEach( function each( tc ) {
		if ( !EXTRA[ tc.name ] ) {
			count += 1;
		}
	});
	assert.strictEqual( count, 54, 'loop cases' );
	assert.strictEqual( cases.length, 54 + Object.keys( EXTRA ).length, 'total cases' );
});

cases.forEach( function each( tc ) {
	test( 'zgemmtr: ' + tc.name + ' (column-major, contiguous)', function t() {
		assertArrayClose( run( tc, 'col', 0.0 ), tc.C, tc.name );
	});
});

cases.forEach( function each( tc ) {
	test( 'zgemmtr: ' + tc.name + ' (row-major, padded with a sentinel, offset)', function t() {
		assertArrayClose( run( tc, 'row', 7.0 ), tc.C, tc.name );
	});
});

cases.forEach( function each( tc ) {
	test( 'zgemmtr: ' + tc.name + ' (negative strides, offset, NaN-poisoned padding)', function t() {
		assertArrayClose( run( tc, 'neg', NaN ), tc.C, tc.name );
	});
});

test( 'zgemmtr: the triangle uplo does not select is neither read nor written', function t() {
	[ 'U_NN_beta3', 'L_NN_beta3', 'U_CT_beta3', 'L_TC_beta2', 'U_NC_beta1', 'L_CN_beta1', 'U_alpha0_betaz', 'L_alpha0_beta0' ].forEach( function each( name ) {
		const tc = byName[ name ];
		const a = argsOf( name );
		const upper = ( a.uplo === 'upper' );
		const C0 = tc.C0.slice();
		let idx;
		let i;
		let j;

		// Poison the other triangle with NaN on input: a read would spread it into the selected triangle.
		for ( j = 0; j < a.N; j++ ) {
			for ( i = 0; i < a.N; i++ ) {
				if ( ( upper && i > j ) || ( !upper && i < j ) ) {
					C0[ 2 * ( i + ( j * a.N ) ) ] = NaN;
					C0[ ( 2 * ( i + ( j * a.N ) ) ) + 1 ] = NaN;
				}
			}
		}
		const out = run( { 'name': name, 'A': tc.A, 'B': tc.B, 'C0': C0 }, 'col', 0.0 );
		for ( j = 0; j < a.N; j++ ) {
			for ( i = 0; i < a.N; i++ ) {
				idx = 2 * ( i + ( j * a.N ) );
				if ( ( upper && i > j ) || ( !upper && i < j ) ) {
					assert.ok( Number.isNaN( out[ idx ] ) && Number.isNaN( out[ idx + 1 ] ), name + ': (' + i + ',' + j + ') untouched' );
				} else {
					assertArrayClose( [ out[ idx ], out[ idx + 1 ] ], [ tc.C[ idx ], tc.C[ idx + 1 ] ], name + ' (' + i + ',' + j + ')' );
				}
			}
		}
	});
});

test( 'zgemmtr: the fixture leaves the other triangle of C unchanged', function t() {
	cases.forEach( function each( tc ) {
		const a = argsOf( tc.name );
		const upper = ( a.uplo === 'upper' );
		let idx;
		let i;
		let j;
		for ( j = 0; j < a.N; j++ ) {
			for ( i = 0; i < a.N; i++ ) {
				idx = 2 * ( i + ( j * a.N ) );
				if ( ( upper && i > j ) || ( !upper && i < j ) ) {
					assert.strictEqual( tc.C[ idx ], tc.C0[ idx ], tc.name );
					assert.strictEqual( tc.C[ idx + 1 ], tc.C0[ idx + 1 ], tc.name );
				}
			}
		}
	});
});

test( 'zgemmtr: beta = 0 does not read C (NaN input is overwritten)', function t() {
	[ 'U_NN_beta1', 'L_TC_beta1', 'U_alpha0_beta0', 'U_TN_k0_beta0' ].forEach( function each( name ) {
		const tc = byName[ name ];
		const C0 = tc.C0.map( function nan() {
			return NaN;
		});
		const a = argsOf( name );
		const out = run( { 'name': name, 'A': tc.A, 'B': tc.B, 'C0': C0 }, 'col', 0.0 );
		let idx;
		let i;
		let j;
		for ( j = 0; j < a.N; j++ ) {
			for ( i = 0; i < a.N; i++ ) {
				idx = 2 * ( i + ( j * a.N ) );
				if ( ( a.uplo === 'upper' && i <= j ) || ( a.uplo === 'lower' && i >= j ) ) {
					assertArrayClose( [ out[ idx ], out[ idx + 1 ] ], [ tc.C[ idx ], tc.C[ idx + 1 ] ], name );
				}
			}
		}
	});
});

test( 'zgemmtr: N = 0 returns C unchanged', function t() {
	const C = new Complex128Array( [ 7.0, 8.0 ] );
	const out = zgemmtr( 'upper', 'no-transpose', 'no-transpose', 0, 2, ALPHA, new Complex128Array( 4 ), 1, 1, 0, new Complex128Array( 4 ), 1, 1, 0, BETAS[ 2 ], C, 1, 1, 0 );
	assert.strictEqual( out, C );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), [ 7.0, 8.0 ] );
});

test( 'zgemmtr throws TypeError for an invalid uplo', function t() {
	assert.throws( function throws() {
		zgemmtr( 'invalid', 'no-transpose', 'no-transpose', 2, 2, ALPHA, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, ZERO, new Complex128Array( 4 ), 1, 2, 0 );
	}, TypeError );
});

test( 'zgemmtr throws TypeError for an invalid transa', function t() {
	assert.throws( function throws() {
		zgemmtr( 'upper', 'invalid', 'no-transpose', 2, 2, ALPHA, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, ZERO, new Complex128Array( 4 ), 1, 2, 0 );
	}, TypeError );
});

test( 'zgemmtr throws TypeError for an invalid transb', function t() {
	assert.throws( function throws() {
		zgemmtr( 'upper', 'no-transpose', 'invalid', 2, 2, ALPHA, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, ZERO, new Complex128Array( 4 ), 1, 2, 0 );
	}, TypeError );
});

test( 'zgemmtr throws RangeError for a negative N', function t() {
	assert.throws( function throws() {
		zgemmtr( 'upper', 'no-transpose', 'no-transpose', -1, 2, ALPHA, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, ZERO, new Complex128Array( 4 ), 1, 2, 0 );
	}, RangeError );
});

test( 'zgemmtr throws RangeError for a negative K', function t() {
	assert.throws( function throws() {
		zgemmtr( 'upper', 'no-transpose', 'no-transpose', 2, -1, ALPHA, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, ZERO, new Complex128Array( 4 ), 1, 2, 0 );
	}, RangeError );
});
