/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dstemr from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dstemr.jsonl' ), 'utf8' ).trim().split( '\n' );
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

// Value of the slots of each array outside the region the routine may touch:
const PAD = -12345.5;


// FUNCTIONS //

/**
* Finds a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	const tc = fixture.find( function find( t ) {
		return t.name === name;
	});
	assert.ok( tc, 'fixture case ' + name );
	return tc;
}

/**
* Runs `dstemr` on a fixture case, with the given layout of every array.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} [opts] - layout options
* @param {integer} [opts.sd=1] - stride of `d`, `e` and `w`
* @param {NonNegativeInteger} [opts.off=0] - offset of every array
* @param {integer} [opts.si=1] - stride of `ISUPPZ`
* @param {boolean} [opts.rowMajor=false] - whether `Z` is row-major
* @param {NonNegativeInteger} [opts.ldpad=0] - padding of the leading dimension of `Z`
* @returns {Object} results
*/
function run( tc, opts ) {
	const o = opts || {};
	const sd = o.sd || 1;
	const off = o.off || 0;
	const si = o.si || 1;
	const N = tc.n;
	const nn = Math.max( N, 1 );
	const ld = nn + ( o.ldpad || 0 );
	const d = new Float64Array( off + ( nn * sd ) );
	const e = new Float64Array( off + ( nn * sd ) );
	const w = new Float64Array( off + ( nn * sd ) );
	const Z = new Float64Array( off + ( ld * nn ) );
	const ISUPPZ = new Int32Array( off + ( 2 * nn * si ) );
	const m = new Int32Array( 1 );
	const tryrac = new Uint8Array( [ tc.tryrac_in ] );
	const WORK = new Float64Array( off + Math.max( 1, 18 * N ) );
	const IWORK = new Int32Array( off + Math.max( 1, 10 * N ) );
	let info;
	let i;
	let j;
	d.fill( PAD );
	e.fill( PAD );
	w.fill( PAD );
	Z.fill( PAD );
	ISUPPZ.fill( -7 );
	for ( i = 0; i < N; i++ ) {
		w[ off + ( i * sd ) ] = 0.0;
		d[ off + ( i * sd ) ] = tc.d_in[ i ];
		e[ off + ( i * sd ) ] = ( i < N - 1 ) ? tc.e_in[ i ] : 0.0;
	}
	const sz1 = ( o.rowMajor ) ? ld : 1;
	const sz2 = ( o.rowMajor ) ? 1 : ld;
	for ( j = 0; j < nn; j++ ) {
		for ( i = 0; i < nn; i++ ) {
			Z[ off + ( i * sz1 ) + ( j * sz2 ) ] = 0.0;
		}
	}
	info = dstemr( JOBZ[ tc.jobz ], RANGE[ tc.range ], N, d, sd, off, e, sd, off, tc.vl, tc.vu, tc.il - 1, tc.iu - 1, m, w, sd, off, Z, sz1, sz2, off, nn, ISUPPZ, si, off, tryrac, WORK, 1, off, IWORK, 1, off );
	const M = m[ 0 ];
	const out = {
		'info': info,
		'm': M,
		'tryrac': tryrac[ 0 ],
		'w': [],
		'wAll': [],
		'z': [],
		'isuppz': [],
		'work1': WORK[ off ],
		'iwork1': IWORK[ off ]
	};
	for ( j = 0; j < N; j++ ) {
		out.wAll.push( w[ off + ( j * sd ) ] );
	}
	for ( j = 0; j < M; j++ ) {
		out.w.push( w[ off + ( j * sd ) ] );
		out.isuppz.push( ISUPPZ[ off + ( 2 * j * si ) ], ISUPPZ[ off + ( ( ( 2 * j ) + 1 ) * si ) ] );
		for ( i = 0; i < N; i++ ) {
			out.z.push( Z[ off + ( i * sz1 ) + ( j * sz2 ) ] );
		}
	}
	return out;
}

/**
* Asserts that the results match the fixture case bit for bit.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} out - results of `run`
*/
function assertMatches( tc, out ) {
	let i;
	assert.equal( out.info, tc.info, 'info' );
	assert.equal( out.m, tc.m, 'm' );
	assert.equal( out.tryrac, tc.tryrac, 'tryrac' );
	assert.equal( out.work1, tc.work1, 'work1' );
	if ( tc.info === 0 ) {
		assert.equal( out.iwork1, tc.iwork1, 'iwork1' );
	}
	for ( i = 0; i < tc.m; i++ ) {
		assert.equal( out.w[ i ], tc.w[ i ], 'w[' + i + ']' );
	}

	// Elements of `w` past `m` (the reference leaves what DLARRE wrote there):
	for ( i = 0; i < tc.n; i++ ) {
		assert.equal( out.wAll[ i ], tc.w_all[ i ], 'w_all[' + i + ']' );
	}
	if ( tc.jobz === 'V' && tc.m > 0 ) {
		for ( i = 0; i < tc.z.length; i++ ) {
			assert.equal( out.z[ i ], tc.z[ i ], 'z[' + i + ']' );
		}
		for ( i = 0; i < tc.isuppz.length; i++ ) {
			// The reference fixture zeroes ISUPPZ; a failed call (INFO > 0) leaves some entries unset.
			if ( tc.info === 0 || tc.isuppz[ i ] !== 0 ) {
				assert.equal( out.isuppz[ i ], tc.isuppz[ i ] - 1, 'isuppz[' + i + '] (0-based)' );
			}
		}
	}
}

/**
* Runs a fixture case and checks it.
*
* @private
* @param {string} name - case name
* @param {Object} [opts] - layout options
* @returns {Object} fixture case
*/
function check( name, opts ) {
	const tc = findCase( name );
	assertMatches( tc, run( tc, opts ) );
	return tc;
}

/**
* Builds the arguments of a valid call on a fixture case, for the validation tests.
*
* @private
* @param {Object} tc - fixture case
* @returns {Array} arguments
*/
function args( tc ) {
	const N = tc.n;
	const d = new Float64Array( N );
	const e = new Float64Array( N );
	d.set( tc.d_in );
	e.set( tc.e_in );
	return [ JOBZ[ tc.jobz ], RANGE[ tc.range ], N, d, 1, 0, e, 1, 0, tc.vl, tc.vu, tc.il - 1, tc.iu - 1, new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N * N ), 1, N, 0, N, new Int32Array( 2 * N ), 1, 0, new Uint8Array( [ 1 ] ), new Float64Array( 18 * N ), 1, 0, new Int32Array( 10 * N ), 1, 0 ];
}

/**
* Calls `dstemr` with the arguments of `args`, some replaced.
*
* @private
* @param {Array} a - arguments
* @param {Object} repl - replacements by position
* @returns {integer} status code
*/
function call( a, repl ) {
	const b = a.slice();
	const keys = Object.keys( repl );
	let i;
	for ( i = 0; i < keys.length; i++ ) {
		b[ Number( keys[ i ] ) ] = repl[ keys[ i ] ];
	}
	return dstemr.apply( null, b );
}


// TESTS //

test( 'dstemr is a function', function t() {
	assert.strictEqual( typeof dstemr, 'function', 'is a function' );
});

test( 'dstemr: N = 0 (quick return)', function t() {
	check( 'n0' );
});

test( 'dstemr: N = 1, every range', function t() {
	check( 'n1_all_v' );
	check( 'n1_all_n' );
	check( 'n1_value_in' );
	check( 'n1_value_out' );
	check( 'n1_value_edge' );
	check( 'n1_index' );
	check( 'n1_value_top' );
});

test( 'dstemr: N = 2 (dlae2/dlaev2), every range', function t() {
	check( 'n2_all_v' );
	check( 'n2_all_n' );
	check( 'n2_value_lo' );
	check( 'n2_value_hi' );
	check( 'n2_index_1' );
	check( 'n2_index_2' );
	check( 'n2_index_2_n' );
});

test( 'dstemr: N = 2 with the eigenvalue of larger magnitude negative (no swap)', function t() {
	check( 'n2_neg_v' );
	check( 'n2_neg_n' );
});

test( 'dstemr: N = 2 diagonal (support of a single row)', function t() {
	check( 'n2_diag' );
	check( 'n2_diag_rev' );
});

test( 'dstemr: N = 2, value ranges with an end exactly at an eigenvalue', function t() {
	check( 'n2_diag_val_25' );
	check( 'n2_diag_val_12' );
	check( 'n2_diag_val_56' );
});

test( 'dstemr: N = 2, equal eigenvalues', function t() {
	check( 'n2_equal' );
});

test( 'dstemr: N = 2 without vectors after a different 2-by-2 problem', function t() {
	check( 'n2_neg_v' );
	check( 'n2_all_n' );
	check( 'n2_all_v' );
	check( 'n2_neg_n' );
});

test( 'dstemr: N = 5, every range, with and without vectors', function t() {
	check( 'n5_all_v' );
	check( 'n5_all_n' );
	check( 'n5_index_v' );
	check( 'n5_index_n' );
	check( 'n5_value_v' );
	check( 'n5_value_n' );
	check( 'n5_value_empty' );
});

test( 'dstemr: tryrac = false', function t() {
	check( 'n5_all_v_norac' );
	check( 'n5_all_n_norac' );
	check( 'graded_all_v_norac' );
});

test( 'dstemr: graded matrix: dlarrr accepts it and dlarrj refines the eigenvalues', function t() {
	const tc = check( 'graded_all_v' );
	assert.equal( tc.tryrac, 1 );
	check( 'graded_all_n' );
	check( 'graded_index_v' );
	check( 'graded_value_n' );
});

test( 'dstemr: dlarrr checks the last row too', function t() {
	const tc = check( 'graded_lastbad_v' );
	assert.equal( tc.tryrac, 0 );
});

test( 'dstemr: tryrac is cleared when the matrix does not define its eigenvalues to high relative accuracy', function t() {
	const tc = check( 'wilk11_all_v' );
	assert.equal( tc.tryrac_in, 1 );
	assert.equal( tc.tryrac, 0 );
	check( 'toeplitz_all_v' );
	check( 'zero_all_v' );
});

test( 'dstemr: split matrix: the eigenvalues (and vectors) of the blocks are sorted', function t() {
	check( 'split_all_v' );
	check( 'split_all_n' );
	check( 'split_index_v' );
	check( 'split_value_v' );
	check( 'split_value_n' );
});

test( 'dstemr: one block: the eigenvalues are left in the order DLARRE gives (not sorted)', function t() {
	const tc = check( 'unsorted_n' );
	assert.ok( tc.w[ 4 ] < tc.w[ 3 ], 'the reference leaves two eigenvalues out of order' );
});

test( 'dstemr: split graded matrix: dlarrj refines each block', function t() {
	check( 'split_graded_v' );
	check( 'split_graded_n' );
	check( 'split_graded_idx' );
	check( 'split_graded_val' );
});

test( 'dstemr: split graded matrix: a block without eigenvalues in the range is skipped by the refinement', function t() {
	check( 'split_graded_val_hi' );
	check( 'split_graded_val_hi_n' );
});

test( 'dstemr: clustered eigenvalues (Wilkinson W11+, glued W6+, 1-2-1)', function t() {
	check( 'wilk11_all_n' );
	check( 'wilk11_index_v' );
	check( 'wilk11_value_v' );
	check( 'glued_all_v' );
	check( 'glued_index_v' );
	check( 'toeplitz_value_v' );
	check( 'wilk11_index_top_n' );
});

test( 'dstemr: a matrix of tiny norm is scaled up', function t() {
	check( 'tiny_all_v' );
	check( 'tiny_value_n' );
});

test( 'dstemr: a matrix of huge norm is scaled down', function t() {
	check( 'huge_all_v' );
	check( 'huge_value_v' );
	check( 'huge_last_v' );
});

test( 'dstemr: subnormal matrix: scaled up, the refinement bounded by the scaled norm', function t() {
	check( 'subnormal_idx_v' );
});

test( 'dstemr: returns 20 + |info| when dlarrv fails (dlarrf finds no new representation)', function t() {
	const tc = check( 'dlarrv_fails' );
	assert.equal( tc.info, 22 );
	check( 'dlarrv_fails_n' );
});

test( 'dstemr: non-unit strides, offsets and row-major or padded Z give the same results', function t() {
	const names = [ 'n1_all_v', 'n2_all_v', 'n2_diag_rev', 'n5_value_v', 'split_all_v', 'split_graded_v', 'graded_value_n', 'glued_index_v', 'huge_all_v' ];
	let i;
	for ( i = 0; i < names.length; i++ ) {
		check( names[ i ], {
			'sd': 2,
			'off': 3,
			'si': 3
		});
		check( names[ i ], {
			'rowMajor': true,
			'ldpad': 2,
			'off': 1
		});
		check( names[ i ], {
			'ldpad': 3
		});
	}
});

test( 'dstemr: nzc = -1 returns the minimum number of columns of Z in its first element', function t() {
	const names = [ 'query_nzc_all', 'query_nzc_index', 'query_nzc_value', 'query_nzc_novec', 'query_nzc_value_last' ];
	let tc;
	let a;
	let i;
	for ( i = 0; i < names.length; i++ ) {
		tc = findCase( names[ i ] );
		a = args( tc );
		a[ 13 ][ 0 ] = -1;
		assert.equal( call( a, {
			'21': -1
		}), tc.info );
		assert.equal( a[ 17 ][ 0 ], tc.z11, names[ i ] + ': Z[0]' );
		assert.equal( a[ 26 ][ 0 ], tc.work1, names[ i ] + ': WORK[0]' );
		assert.equal( a[ 29 ][ 0 ], tc.iwork1, names[ i ] + ': IWORK[0]' );
		assert.equal( a[ 13 ][ 0 ], -1, names[ i ] + ': m is not set' );
	}
});

test( 'dstemr: nzc = -1 with N = 0 writes 0 to Z', function t() {
	const Z = new Float64Array( [ 5.0 ] );
	const info = dstemr( 'compute-vectors', 'all', 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, 0.0, 0.0, 1, 0, new Int32Array( 1 ), new Float64Array( 1 ), 1, 0, Z, 1, 1, 0, -1, new Int32Array( 2 ), 1, 0, new Uint8Array( 1 ), new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, 0 );
	assert.equal( Z[ 0 ], 0.0 );
});

test( 'dstemr: the minimum workspace is the reference\'s (its LWORK = -1 query)', function t() {
	const tv = findCase( 'query_lwork_v' );
	const tn = findCase( 'query_lwork_n' );
	const tc = findCase( 'n5_all_v' );
	let a = args( tc );
	assert.equal( call( a, {
		'26': new Float64Array( tv.work1 ),
		'29': new Int32Array( tv.iwork1 )
	}), 0 );
	assert.throws( function f() {
		call( a, {
			'26': new Float64Array( tv.work1 - 1 )
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'29': new Int32Array( tv.iwork1 - 1 )
		});
	}, RangeError );
	a = args( findCase( 'n5_all_n' ) );
	assert.equal( call( a, {
		'26': new Float64Array( tn.work1 ),
		'29': new Int32Array( tn.iwork1 )
	}), 0 );
	assert.throws( function f() {
		call( a, {
			'26': new Float64Array( tn.work1 - 1 )
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'29': new Int32Array( tn.iwork1 - 1 )
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'26': null
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'29': null
		});
	}, RangeError );
});

test( 'dstemr: throws on invalid arguments', function t() {
	const a = args( findCase( 'n5_value_v' ) );
	assert.throws( function f() {
		call( a, {
			'0': 'foo'
		});
	}, TypeError );
	assert.throws( function f() {
		call( a, {
			'1': 'foo'
		});
	}, TypeError );
	assert.throws( function f() {
		call( a, {
			'2': -1
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'9': 3.0,
			'10': 3.0
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'1': 'index',
			'11': -1,
			'12': 1
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'1': 'index',
			'11': 5,
			'12': 5
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'1': 'index',
			'11': 2,
			'12': 1
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'1': 'index',
			'11': 2,
			'12': 5
		});
	}, RangeError );

	// The 0-based bounds themselves are accepted (N = 5):
	assert.equal( call( a, {
		'1': 'index',
		'11': 0,
		'12': 4
	}), 0 );
	assert.equal( call( a, {
		'1': 'index',
		'11': 4,
		'12': 4
	}), 0 );
	assert.throws( function f() {
		call( a, {
			'27': 2
		});
	}, RangeError );
	assert.throws( function f() {
		call( a, {
			'30': 2
		});
	}, RangeError );
});

test( 'dstemr: throws when nzc is smaller than the number of eigenvectors wanted', function t() {
	const tv = findCase( 'n5_value_v' );
	let a = args( tv );
	assert.equal( tv.m, 2 );
	assert.throws( function f() {
		call( a, {
			'21': 1
		});
	}, RangeError );
	assert.equal( call( a, {
		'21': 2
	}), 0 );
	a = args( findCase( 'n5_all_v' ) );
	assert.throws( function f() {
		call( a, {
			'21': 4
		});
	}, RangeError );
	a = args( findCase( 'n5_index_v' ) );
	assert.throws( function f() {
		call( a, {
			'21': 2
		});
	}, RangeError );
	assert.equal( call( a, {
		'21': 3
	}), 0 );
	a = args( findCase( 'n5_all_n' ) );
	assert.equal( call( a, {
		'21': 0
	}), 0 );
});

/**
* Runs `dstemr` on a 2-by-2 matrix and returns its outputs.
*
* @private
* @param {string} jobz - job
* @param {string} range - range
* @param {Array<number>} dd - diagonal
* @param {number} ee - off-diagonal
* @param {integer} il - 0-based index of the smallest eigenvalue wanted
* @param {integer} iu - 0-based index of the largest eigenvalue wanted
* @returns {Object} outputs (only the first `m` columns of `Z` and pairs of `ISUPPZ`)
*/
function run2( jobz, range, dd, ee, il, iu ) {
	const m = new Int32Array( 1 );
	const w = new Float64Array( 2 ).fill( PAD );
	const Z = new Float64Array( 4 ).fill( PAD );
	const ISUPPZ = new Int32Array( 4 ).fill( -9 );
	const info = dstemr( jobz, range, 2, new Float64Array( dd ), 1, 0, new Float64Array( [ ee, 0.0 ] ), 1, 0, 0.0, 0.0, il, iu, m, w, 1, 0, Z, 1, 2, 0, 2, ISUPPZ, 1, 0, new Uint8Array( [ 1 ] ), new Float64Array( 36 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	return {
		'info': info,
		'm': m[ 0 ],
		'w': Array.from( w ),
		'Z': Array.from( Z ),
		'ISUPPZ': Array.from( ISUPPZ )
	};
}

test( 'dstemr: N = 2, range index (il, iu) = (0, 0), (1, 1) and (0, 1) select the smaller, the larger and both eigenpairs of range all', function t() {
	// Each with the eigenvalue of larger magnitude positive (dlaev2's pair is swapped) and negative (not swapped):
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
			'w': [ all.w[ 0 ], PAD ],
			'Z': [ all.Z[ 0 ], all.Z[ 1 ], PAD, PAD ],
			'ISUPPZ': [ all.ISUPPZ[ 0 ], all.ISUPPZ[ 1 ], -9, -9 ]
		}, k + ': (0, 0)' );

		out = run2( 'compute-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 1, 1 );
		assert.deepStrictEqual( out, {
			'info': 0,
			'm': 1,
			'w': [ all.w[ 1 ], PAD ],
			'Z': [ all.Z[ 2 ], all.Z[ 3 ], PAD, PAD ],
			'ISUPPZ': [ all.ISUPPZ[ 2 ], all.ISUPPZ[ 3 ], -9, -9 ]
		}, k + ': (1, 1)' );

		// Without vectors:
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 0 );
		assert.equal( out.m, 1, k + ': no-vectors (0, 0): m' );
		assert.deepStrictEqual( out.w, [ all.w[ 0 ], PAD ], k + ': no-vectors (0, 0): w' );
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 1, 1 );
		assert.equal( out.m, 1, k + ': no-vectors (1, 1): m' );
		assert.deepStrictEqual( out.w, [ all.w[ 1 ], PAD ], k + ': no-vectors (1, 1): w' );
		out = run2( 'no-vectors', 'index', cases[ k ][ 0 ], cases[ k ][ 1 ], 0, 1 );
		assert.equal( out.m, 2, k + ': no-vectors (0, 1): m' );
		assert.deepStrictEqual( out.w, all.w, k + ': no-vectors (0, 1): w' );
	}
	// The eigenvalues of [ 1 0.5; 0.5 3 ] are 2 -/+ sqrt( 1.25 ):
	all = run2( 'compute-vectors', 'all', cases[ 0 ][ 0 ], cases[ 0 ][ 1 ], 0, 1 );
	assert.ok( Math.abs( all.w[ 0 ] - ( 2.0 - Math.sqrt( 1.25 ) ) ) <= 1e-15, 'w[0]' );
	assert.ok( Math.abs( all.w[ 1 ] - ( 2.0 + Math.sqrt( 1.25 ) ) ) <= 1e-15, 'w[1]' );
});
