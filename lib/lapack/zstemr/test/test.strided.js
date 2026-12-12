/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines, max-lines-per-function */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zstemr from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

// Each case runs ZSTEMR on a symmetric tridiagonal matrix (`d_in`, `e_in`; the reference test sets `E(N) = 0` before the call) and records every output. Every output is compared bit for bit: the eigenvalues of the Wilkinson and glued matrices are clustered, but the algorithm is deterministic, so no last-bit freedom is needed.
const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zstemr.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});

const JOBZ = {
	'V': 'compute-vectors',
	'N': 'no-vectors'
};
const RANGE = {
	'A': 'all',
	'V': 'value',
	'I': 'index'
};


// FUNCTIONS //

/**
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
	const tc = fixture.find( function find( t ) {
		return t.name === name;
	});
	if ( !tc ) {
		throw new Error( 'missing fixture case: ' + name );
	}
	return tc;
}

/**
* Returns a copy of an array with `1` subtracted from each element (1-based to 0-based indices).
*
* @private
* @param {Array<integer>} arr - 1-based indices
* @returns {Array<integer>} 0-based indices
*/
function minus1( arr ) {
	return arr.map( function sub( v ) {
		return v - 1;
	});
}

/**
* Returns the offset of the first element of an `n`-element strided vector placed after `pad` leading slots.
*
* @private
* @param {integer} n - number of elements
* @param {integer} stride - stride (may be negative)
* @param {integer} pad - number of leading slots
* @returns {integer} offset
*/
function firstOffset( n, stride, pad ) {
	return ( stride > 0 ) ? pad : pad + ( ( n - 1 ) * ( -stride ) );
}

/**
* Places `values` into a new typed array of `n` elements with stride `stride` after `pad` leading slots (and `pad` trailing ones), filling the other slots with `fill`.
*
* @private
* @param {Array<number>} values - values (at most `n`)
* @param {integer} n - number of elements of the vector
* @param {integer} stride - stride (may be negative)
* @param {integer} pad - leading and trailing padding
* @param {number} fill - fill value for unused slots
* @param {Function} Ctor - typed array constructor
* @returns {TypedArray} strided array
*/
function place( values, n, stride, pad, fill, Ctor ) {
	const out = new Ctor( pad + ( Math.abs( stride ) * Math.max( n - 1, 0 ) ) + 1 + pad );
	const o = firstOffset( n, stride, pad );
	let i;
	out.fill( fill );
	for ( i = 0; i < values.length; i++ ) {
		out[ o + ( i * stride ) ] = values[ i ];
	}
	return out;
}

/**
* Gathers `n` elements of a strided array.
*
* @private
* @param {TypedArray} x - array
* @param {integer} n - number of elements
* @param {integer} stride - stride
* @param {integer} offset - offset
* @returns {Array<number>} elements
*/
function gather( x, n, stride, offset ) {
	const out = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		out.push( x[ offset + ( i * stride ) ] );
	}
	return out;
}

/**
* Runs `zstemr` on a fixture case with a given storage layout and returns the outputs in the fixture's (column-major, contiguous) form.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} layout - layout: `s` (vector stride), `p` (vector padding), `zs1`, `zs2`, `oz` (matrix strides and offset, complex elements; functions of `N`), `ow` (workspace offset), `sw` (workspace stride, default 1)
* @returns {Object} outputs
*/
function run( tc, layout ) {
	const s = layout.s;
	const p = layout.p;
	const n = tc.n;
	const nn = Math.max( n, 1 );
	const ecopy = ( tc.e_in || [] ).slice();
	if ( n > 0 ) {
		ecopy[ n - 1 ] = 0.0;
	}
	const d = place( tc.d_in || [], nn, s, p, NaN, Float64Array );
	const e = place( ecopy, nn, s, p, NaN, Float64Array );
	const w = place( [], nn, s, p, NaN, Float64Array );
	const ISUPPZ = place( [], 2 * nn, s, p, -9, Int32Array );
	const od = firstOffset( nn, s, p );
	const oi = firstOffset( 2 * nn, s, p );
	const zs1 = layout.zs1( nn );
	const zs2 = layout.zs2( nn );
	const Z = new Complex128Array( layout.oz + ( ( nn - 1 ) * zs1 ) + ( ( nn - 1 ) * zs2 ) + 1 + layout.oz );
	const Zv = reinterpret( Z, 0 );
	const lw = ( tc.jobz === 'V' ) ? 18 * n : 12 * n;
	const liw = ( tc.jobz === 'V' ) ? 10 * n : 8 * n;
	const sw = layout.sw || 1;
	const WORK = new Float64Array( layout.ow + ( lw * sw ) + 1 ).fill( NaN ); // one guard slot past the workspace
	const IWORK = new Int32Array( layout.ow + ( liw * sw ) + 1 ).fill( 3 ); // one guard slot past the workspace
	const m = new Int32Array( [ -1 ] );
	const tryrac = new Uint8Array( [ tc.tryrac_in ] );
	const written = new Set();
	const z = [];
	let ncols;
	let iz;
	let i;
	let j;

	Zv.fill( NaN );
	const info = zstemr( JOBZ[ tc.jobz ], RANGE[ tc.range ], n, d, s, od, e, s, od, tc.vl, tc.vu, tc.il - 1, tc.iu - 1, m, w, s, od, Z, zs1, zs2, layout.oz, tc.nzc, ISUPPZ, s, oi, tryrac, WORK, sw, layout.ow, IWORK, sw, layout.ow );
	ncols = ( tc.jobz === 'V' ) ? Math.max( m[ 0 ], 0 ) : 0;
	for ( j = 0; j < ncols; j++ ) {
		for ( i = 0; i < n; i++ ) {
			iz = 2 * ( layout.oz + ( i * zs1 ) + ( j * zs2 ) );
			z.push( Zv[ iz ], Zv[ iz + 1 ] );
			written.add( iz );
		}
	}
	if ( tc.nzc === -1 || ( n === 1 && tc.jobz === 'V' ) ) {
		written.add( 2 * layout.oz );
	}
	let outside = 0;
	for ( i = 0; i < Zv.length; i += 2 ) {
		if ( !written.has( i ) && ( !Number.isNaN( Zv[ i ] ) || !Number.isNaN( Zv[ i + 1 ] ) ) ) {
			outside += 1;
		}
	}
	return {
		'info': info,
		'm': m[ 0 ],
		'tryrac': tryrac[ 0 ],
		'work1': WORK[ layout.ow ],
		'iwork1': IWORK[ layout.ow ],
		'workGuard': WORK[ layout.ow + ( lw * sw ) ],
		'iworkGuard': IWORK[ layout.ow + ( liw * sw ) ],
		'outside': outside,
		'z11re': Zv[ 2 * layout.oz ],
		'z11im': Zv[ ( 2 * layout.oz ) + 1 ],
		'z': z,
		'w': gather( w, Math.max( m[ 0 ], 0 ), s, od ),
		'isuppz': gather( ISUPPZ, 2 * Math.max( m[ 0 ], 1 ), s, oi ),
		'd': gather( d, n, s, od ),
		'e': gather( e, n, s, od )
	};
}

/**
* Asserts that doubles equal a fixture's values: bit for bit (the sign of a zero included) in the reference-exact mode, by value otherwise. The eigenvectors' imaginary parts are zeros whose sign comes from `zlar1v`'s mixed real-by-complex products, which only the reference-exact mode reproduces (ticket 0152).
*
* @private
* @param {Array<number>} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - message
*/
function assertValues( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( EXACT ) {
			assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		} else {
			assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		}
	}
}

/**
* Asserts that outputs match a fixture case bit for bit.
*
* @private
* @param {Object} out - outputs of `run`
* @param {Object} tc - fixture case
*/
function assertMatches( out, tc ) {
	assert.equal( out.info, tc.info, 'info' );
	assert.equal( out.m, tc.m, 'm' );
	assert.equal( out.tryrac, tc.tryrac, 'tryrac' );
	if ( tc.n > 0 ) {
		assert.equal( out.work1, tc.work1, 'WORK[0]' );
		assert.equal( out.iwork1, tc.iwork1, 'IWORK[0]' );
	}
	assert.ok( Number.isNaN( out.workGuard ), 'WORK written past its end' );
	assert.equal( out.iworkGuard, 3, 'IWORK written past its end' );
	assert.equal( out.outside, 0, 'elements of Z outside the N-by-M matrix written' );
	if ( tc.nzc === -1 ) {
		assert.equal( out.z11re, tc.z11re, 'Z[0] (query result)' );
		assert.ok( Object.is( out.z11im, tc.z11im ), 'Z[0] imaginary part' );
		return;
	}
	if ( tc.m > 0 ) {
		assertValues( out.w, tc.w, 'w' );
	}
	if ( tc.z ) {
		assertValues( out.z, tc.z, 'z' );
		assert.deepEqual( out.isuppz, minus1( tc.isuppz ), 'isuppz' );
	}
	if ( tc.isuppz2 ) {
		assert.equal( out.z11re, tc.z11re, 'Z[0]' );
		assert.deepEqual( out.isuppz.slice( 0, 2 ), minus1( tc.isuppz2 ), 'isuppz (N = 1)' );
	}
	if ( tc.n > 0 ) {
		assertValues( out.d, tc.d, 'd' );
		assertValues( out.e, tc.e, 'e' );
	}
}

const CONTIGUOUS = {
	's': 1,
	'p': 0,
	'zs1': function zs1() {
		return 1;
	},
	'zs2': function zs2( n ) {
		return n;
	},
	'oz': 0,
	'ow': 0
};

const PADDED = {
	's': 2,
	'p': 3,
	'zs1': function zs1() {
		return 1;
	},
	'zs2': function zs2( n ) {
		return n + 3;
	},
	'oz': 4,
	'ow': 5,
	'sw': 2
};

const NEGATIVE = {
	's': -1,
	'p': 1,
	'zs1': function zs1( n ) {
		return n + 1;
	},
	'zs2': function zs2() {
		return 1;
	},
	'oz': 2,
	'ow': 1
};

const NEGATIVE2 = {
	's': -3,
	'p': 2,
	'zs1': function zs1() {
		return 2;
	},
	'zs2': function zs2( n ) {
		return ( 2 * n ) + 1;
	},
	'oz': 1,
	'ow': 7
};


// TESTS //

test( 'zstemr is a function', function t() {
	assert.strictEqual( typeof zstemr, 'function', 'is a function' );
});

fixture.forEach( function each( tc ) {
	test( 'zstemr: ' + tc.name + ' matches the reference (contiguous)', function t() {
		assertMatches( run( tc, CONTIGUOUS ), tc );
	});
});

[ 'n1_v_a', 'n1_v_v_out', 'n2_v_a', 'n2_swap_v_a', 'n2_v_i2', 'n2_n_a', 'n6_v_a', 'n6_n_i', 'n6_query_v', 'n9_split_v_a', 'n9_split_n_v', 'n9_split_v_v_first', 'wilk21p3_v_a', 'wilk21p3_v_v', 'glued_w7_v_a', 'n6_tiny_v_v', 'n6_huge_n_v' ].forEach( function each( name ) {
	test( 'zstemr: ' + name + ' matches the reference (strided vectors, padded Z, strided workspace)', function t() {
		const tc = findCase( name );
		assertMatches( run( tc, PADDED ), tc );
	});
	test( 'zstemr: ' + name + ' matches the reference (negative strides, row-major Z)', function t() {
		const tc = findCase( name );
		assertMatches( run( tc, NEGATIVE ), tc );
	});
	test( 'zstemr: ' + name + ' matches the reference (stride -3, Z with stride 2)', function t() {
		const tc = findCase( name );
		assertMatches( run( tc, NEGATIVE2 ), tc );
	});
});

test( 'zstemr: N = 0 returns m = 0 and does not read the arrays', function t() {
	const m = new Int32Array( [ 7 ] );
	const tryrac = new Uint8Array( [ 1 ] );
	const info = zstemr( 'compute-vectors', 'all', 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 0.0, 0.0, 0, 0, m, new Float64Array( 0 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, 0, new Int32Array( 2 ), 1, 0, tryrac, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], 0, 'm' );
	assert.equal( tryrac[ 0 ], 1, 'tryrac unchanged' );
});

test( 'zstemr: nzc larger than needed is accepted', function t() {
	const tc = findCase( 'n6_v_i' );
	const out = run( Object.assign( {}, tc, {
		'nzc': 6
	}), CONTIGUOUS );
	assertMatches( out, tc );
});

test( 'zstemr: the query (nzc = -1) leaves the other outputs alone', function t() {
	const tc = findCase( 'n6_query_v' );
	const d = new Float64Array( tc.d_in );
	const e = new Float64Array( tc.e_in );
	const w = new Float64Array( 6 ).fill( 5.0 );
	const m = new Int32Array( [ -4 ] );
	const Z = new Complex128Array( 36 );
	const ISUPPZ = new Int32Array( 12 ).fill( -9 );
	const info = zstemr( 'compute-vectors', 'value', 6, d, 1, 0, e, 1, 0, tc.vl, tc.vu, 0, 0, m, w, 1, 0, Z, 1, 6, 0, -1, ISUPPZ, 1, 0, new Uint8Array( [ 1 ] ), new Float64Array( 108 ), 1, 0, new Int32Array( 60 ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( reinterpret( Z, 0 )[ 0 ], tc.z11re, 'number of columns needed' );
	assert.equal( m[ 0 ], -4, 'm not set' );
	assert.deepEqual( Array.from( w ), new Array( 6 ).fill( 5.0 ), 'w not set' );
	assert.deepEqual( Array.from( ISUPPZ ), new Array( 12 ).fill( -9 ), 'ISUPPZ not set' );
	assert.deepEqual( Array.from( d ), tc.d_in.slice( 0, 6 ), 'd not changed' );
});

test( 'zstemr: throws TypeError for an invalid jobz', function t() {
	assert.throws( function throws() {
		zstemr( 'invalid', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, TypeError );
});

test( 'zstemr: throws TypeError for an invalid range', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'invalid', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, TypeError );
});

test( 'zstemr: throws RangeError for a negative N', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'all', -1, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
});

test( 'zstemr: throws RangeError for vu <= vl', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'value', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 1.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
});

test( 'zstemr: throws RangeError for il out of range', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, -1, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 2, 2, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
});

test( 'zstemr: throws RangeError for iu out of range', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 2, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
});

test( 'zstemr: accepts the 0-based index bounds il = 0, iu = N-1 and il = iu = N-1', function t() {
	const m = new Int32Array( 1 );
	const w = new Float64Array( 2 );
	let info = zstemr( 'compute-vectors', 'index', 2, new Float64Array( [ 1.0, 3.0 ] ), 1, 0, new Float64Array( [ 0.5, 0.0 ] ), 1, 0, 0.0, 1.0, 0, 1, m, w, 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	assert.equal( info, 0, 'info (0, N-1)' );
	assert.equal( m[ 0 ], 2, 'm (0, N-1)' );
	info = zstemr( 'compute-vectors', 'index', 2, new Float64Array( [ 1.0, 3.0 ] ), 1, 0, new Float64Array( [ 0.5, 0.0 ] ), 1, 0, 0.0, 1.0, 1, 1, m, w, 1, 0, new Complex128Array( 2 ), 1, 2, 0, 1, new Int32Array( 2 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	assert.equal( info, 0, 'info (N-1, N-1)' );
	assert.equal( m[ 0 ], 1, 'm (N-1, N-1)' );
});

test( 'zstemr: throws RangeError when nzc is below the number of eigenvectors computed', function t() {
	const d = new Float64Array( [ 1.0, 3.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	// All eigenvalues: N columns.
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'all', 2, d, 1, 0, e, 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 1, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	// Both eigenvalues (0.88..., 3.11...) lie in (0, 4]: 2 columns.
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'value', 2, d, 1, 0, e, 1, 0, 0.0, 4.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 1, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	// Indices 0 to 1 (0-based): 2 columns.
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'index', 2, d, 1, 0, e, 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 1, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
});

test( 'zstemr: nzc = 0 is enough when no eigenvectors are wanted', function t() {
	const w = new Float64Array( 2 );
	const info = zstemr( 'no-vectors', 'all', 2, new Float64Array( [ 1.0, 3.0 ] ), 1, 0, new Float64Array( [ 0.5, 0.0 ] ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), w, 1, 0, new Complex128Array( 1 ), 1, 1, 0, 0, new Int32Array( 2 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 24 ), 1, 0, new Int32Array( 16 ), 1, 0 );
	const tc = findCase( 'n2_n_a' );
	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( w ), tc.w, 'w' );
});

test( 'zstemr: throws RangeError for a short workspace', function t() {
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 35 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 36 ), 1, 0, new Int32Array( 19 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'no-vectors', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 23 ), 1, 0, new Int32Array( 16 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'no-vectors', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 24 ), 1, 0, new Int32Array( 15 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'no-vectors', 'all', 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, 2, new Int32Array( 4 ), 1, 0, new Uint8Array( 1 ), null, 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'zstemr: N = 2 eigenvalues only, after a call with vectors on another matrix', function t() {
	// The 2-by-2 paths keep their eigenvalues in module-level scratch; each call must compute its own.
	assertMatches( run( findCase( 'n2_v_a' ), CONTIGUOUS ), findCase( 'n2_v_a' ) );
	assertMatches( run( findCase( 'n2_swap_n_a' ), CONTIGUOUS ), findCase( 'n2_swap_n_a' ) );
	assertMatches( run( findCase( 'n2_equal_n_a' ), CONTIGUOUS ), findCase( 'n2_equal_n_a' ) );
});

/**
* Runs `zstemr` on a 2-by-2 matrix and returns its outputs.
*
* @private
* @param {string} jobz - job
* @param {string} range - range
* @param {Array<number>} dd - diagonal
* @param {number} ee - off-diagonal
* @param {integer} il - 0-based index of the smallest eigenvalue wanted
* @param {integer} iu - 0-based index of the largest eigenvalue wanted
* @returns {Object} outputs
*/
function run2( jobz, range, dd, ee, il, iu ) {
	const m = new Int32Array( 1 );
	const w = new Float64Array( 2 ).fill( -12345.5 );
	const Z = new Complex128Array( 4 );
	const ISUPPZ = new Int32Array( 4 ).fill( -9 );
	reinterpret( Z, 0 ).fill( -12345.5 );
	const info = zstemr( jobz, range, 2, new Float64Array( dd ), 1, 0, new Float64Array( [ ee, 0.0 ] ), 1, 0, 0.0, 0.0, il, iu, m, w, 1, 0, Z, 1, 2, 0, 2, ISUPPZ, 1, 0, new Uint8Array( [ 1 ] ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	return {
		'info': info,
		'm': m[ 0 ],
		'w': Array.from( w ),
		'Z': Array.from( reinterpret( Z, 0 ) ),
		'ISUPPZ': Array.from( ISUPPZ )
	};
}

test( 'zstemr: N = 2, range index (il, iu) = (0, 0), (1, 1) and (0, 1) select the smaller, the larger and both eigenpairs of range all', function t() {
	// The eigenvalue of larger magnitude positive (dlaev2's pair is swapped) and negative (not swapped):
	const P = -12345.5;
	const cases = [
		[ [ 1.0, 3.0 ], 0.5 ],
		[ [ -1.0, -3.0 ], 0.5 ],
		[ [ 2.0, -0.25 ], -1.5 ]
	];
	let all;
	let out;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		all = run2( 'compute-vectors', 'all', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 1 );
		assert.equal( all.info, 0 );
		assert.equal( all.m, 2 );
		assert.ok( all.w[ 0 ] < all.w[ 1 ], 'ascending' );

		out = run2( 'compute-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 1 );
		assert.deepStrictEqual( out, all, k + ': (0, 1)' );

		out = run2( 'compute-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 0 );
		assert.deepStrictEqual( out, {
			'info': 0,
			'm': 1,
			'w': [ all.w[ 0 ], P ],
			'Z': all.Z.slice( 0, 4 ).concat( [ P, P, P, P ] ),
			'ISUPPZ': [ all.ISUPPZ[ 0 ], all.ISUPPZ[ 1 ], -9, -9 ]
		}, k + ': (0, 0)' );

		out = run2( 'compute-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 1, 1 );
		assert.deepStrictEqual( out, {
			'info': 0,
			'm': 1,
			'w': [ all.w[ 1 ], P ],
			'Z': all.Z.slice( 4, 8 ).concat( [ P, P, P, P ] ),
			'ISUPPZ': [ all.ISUPPZ[ 2 ], all.ISUPPZ[ 3 ], -9, -9 ]
		}, k + ': (1, 1)' );

		// Without vectors:
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 0 );
		assert.equal( out.m, 1, k + ': no-vectors (0, 0): m' );
		assert.deepStrictEqual( out.w, [ all.w[ 0 ], P ], k + ': no-vectors (0, 0): w' );
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 1, 1 );
		assert.equal( out.m, 1, k + ': no-vectors (1, 1): m' );
		assert.deepStrictEqual( out.w, [ all.w[ 1 ], P ], k + ': no-vectors (1, 1): w' );
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 1 );
		assert.equal( out.m, 2, k + ': no-vectors (0, 1): m' );
		assert.deepStrictEqual( out.w, all.w, k + ': no-vectors (0, 1): w' );
	}
	// The eigenvalues of [ 1 0.5; 0.5 3 ] are 2 -/+ sqrt( 1.25 ), with real eigenvectors:
	all = run2( 'compute-vectors', 'all', cases[ 0 ][ 0 ], cases[ 0 ][ 1 ], 0, 1 );
	assert.ok( Math.abs( all.w[ 0 ] - ( 2.0 - Math.sqrt( 1.25 ) ) ) <= 1e-15, 'w[0]' );
	assert.ok( Math.abs( all.w[ 1 ] - ( 2.0 + Math.sqrt( 1.25 ) ) ) <= 1e-15, 'w[1]' );
	assert.deepStrictEqual( [ all.Z[ 1 ], all.Z[ 3 ], all.Z[ 5 ], all.Z[ 7 ] ], [ 0.0, 0.0, 0.0, 0.0 ], 'imaginary parts' );
});
