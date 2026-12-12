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
import dlarrv from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dlarrv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});
const MINRGP = 1.0e-3;

// Value of the slots of each array outside the region the routine may touch (finite, so that a stray read changes a result and a stray write is seen):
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
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Scatters `values` into a new array of type `Ctor` with the given positive stride and offset (unused slots are `fill`).
*
* @private
* @param {Function} Ctor - array constructor
* @param {Array} values - values
* @param {PositiveInteger} stride - stride
* @param {NonNegativeInteger} offset - offset of the first element
* @param {number} fill - value of the unused slots
* @returns {TypedArray} strided array
*/
function scatter( Ctor, values, stride, offset, fill ) {
	const n = values.length;
	const out = new Ctor( offset + ( Math.max( n, 1 ) * stride ) + 2 );
	let i;
	out.fill( fill );
	for ( i = 0; i < n; i++ ) {
		out[ offset + ( i * stride ) ] = values[ i ];
	}
	return out;
}

/**
* Gathers `n` values from a strided array.
*
* @private
* @param {TypedArray} x - strided array
* @param {NonNegativeInteger} n - number of values
* @param {PositiveInteger} stride - stride
* @param {NonNegativeInteger} offset - offset of the first element
* @returns {Array} values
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
* Returns the indices of `x` outside the strided region (`n` elements from `offset`) that no longer hold `fill`.
*
* @private
* @param {TypedArray} x - strided array
* @param {NonNegativeInteger} n - number of elements in the region
* @param {PositiveInteger} stride - stride
* @param {NonNegativeInteger} offset - offset of the first element
* @param {number} fill - value of the slots outside the region
* @returns {Array} changed indices
*/
function padChanged( x, n, stride, offset, fill ) {
	const out = [];
	let i;
	for ( i = 0; i < x.length; i++ ) {
		if ( i >= offset && i < offset + ( n * stride ) && ( i - offset ) % stride === 0 ) {
			continue;
		}
		if ( !Object.is( x[ i ], fill ) ) {
			out.push( i );
		}
	}
	return out;
}

/**
* Runs `dlarrv` on a fixture case's inputs (the outputs of `dlarre` in the Fortran test), converting its 1-based index arrays to 0-based.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} [opts] - layout options
* @returns {Object} outputs
*/
function run( tc, opts ) {
	const o = opts || {};
	const s = o.stride || 1;
	const off = o.offset || 0;
	const N = tc.n;
	const M = tc.m;
	const ldz = o.ldz || Math.max( N, 1 );
	const rowMajor = !!o.rowMajor;
	const sz1 = ( rowMajor ) ? ldz : 1;
	const sz2 = ( rowMajor ) ? 1 : ldz;
	const minus1 = function sub( v ) {
		return v - 1;
	};
	// The slots after IBLOCK hold the last block number, so reading past M would extend the last block:
	const lastBlock = tc.iblock[ M - 1 ] - 1;
	const d = scatter( Float64Array, tc.d_in, s, off, PAD );
	const l = scatter( Float64Array, tc.l_in, s, off, PAD );
	const ISPLIT = scatter( Int32Array, tc.isplit.map( minus1 ), s, off, -99 );
	const w = scatter( Float64Array, tc.w_in, s, off, PAD );
	const WERR = scatter( Float64Array, tc.werr_in, s, off, PAD );
	const WGAP = scatter( Float64Array, tc.wgap_in, s, off, PAD );
	const IBLOCK = scatter( Int32Array, tc.iblock.map( minus1 ), s, off, lastBlock );
	const INDEXW = scatter( Int32Array, tc.indexw.map( minus1 ), s, off, -99 );
	const GERS = scatter( Float64Array, tc.gers, s, off, PAD );
	const Z = new Float64Array( off + ( ldz * Math.max( M, N, 1 ) ) + 3 ).fill( -7.5 );
	const ISUPPZ = scatter( Int32Array, new Array( 2 * M ).fill( -100 ), s, off, -99 );
	const WORK = new Float64Array( off + ( 12 * N ) + 1 ).fill( NaN );
	const IWORK = new Int32Array( off + ( 7 * N ) + 1 ).fill( -7 );
	const dol = ( o.dol === void 0 ) ? tc.dol - 1 : o.dol;
	const dou = ( o.dou === void 0 ) ? tc.dou - 1 : o.dou;
	const info = dlarrv( N, tc.vl, tc.vu, d, s, off, l, s, off, tc.pivmin, ISPLIT, s, off, M, dol, dou, MINRGP, tc.rtol1, tc.rtol2, w, s, off, WERR, s, off, WGAP, s, off, IBLOCK, s, off, INDEXW, s, off, GERS, s, off, Z, sz1, sz2, off, ISUPPZ, s, off, WORK, 1, off, IWORK, 1, off );
	const z = [];
	const zpos = {};
	const pad = [];
	let i;
	let j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			z.push( Z[ off + ( i * sz1 ) + ( j * sz2 ) ] );
			zpos[ off + ( i * sz1 ) + ( j * sz2 ) ] = true;
		}
	}
	for ( i = 0; i < Z.length; i++ ) {
		if ( !zpos[ i ] && Z[ i ] !== -7.5 ) {
			pad.push( 'Z[' + i + ']' );
		}
	}
	const arrays = [ [ 'd', d, N, PAD ], [ 'l', l, N, PAD ], [ 'w', w, M, PAD ], [ 'WERR', WERR, M, PAD ], [ 'WGAP', WGAP, M, PAD ], [ 'GERS', GERS, 2 * N, PAD ], [ 'ISUPPZ', ISUPPZ, 2 * M, -99 ] ];
	for ( i = 0; i < arrays.length; i++ ) {
		if ( padChanged( arrays[ i ][ 1 ], arrays[ i ][ 2 ], s, off, arrays[ i ][ 3 ] ).length ) {
			pad.push( arrays[ i ][ 0 ] );
		}
	}
	return {
		'pad': pad,
		'info': info,
		'w': gather( w, M, s, off ),
		'werr': gather( WERR, M, s, off ),
		'wgap': gather( WGAP, M, s, off ),
		'd': gather( d, N, s, off ),
		'l': gather( l, N, s, off ),
		'isuppz': gather( ISUPPZ, 2 * M, s, off ),
		'z': z
	};
}

/**
* Checks every output of `dlarrv` on a fixture case bit for bit.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} out - outputs from `run`
*/
function assertMatches( tc, out ) {
	assert.deepStrictEqual( out.pad, [], 'nothing outside the arrays is written' );
	assert.equal( out.info, tc.info, 'info' );
	assert.deepStrictEqual( out.w, tc.w, 'w' );
	assert.deepStrictEqual( out.werr, tc.werr, 'werr' );
	assert.deepStrictEqual( out.wgap, tc.wgap, 'wgap' );
	assert.deepStrictEqual( out.d, tc.d, 'd' );
	assert.deepStrictEqual( out.l, tc.l, 'l' );
	assert.deepStrictEqual( out.z, tc.z, 'z' );
	assertSupport( tc, out.isuppz );
}

/**
* Checks the 0-based support against the reference's 1-based one (entries not written keep the sentinel, `-99` in the reference and `-100` here).
*
* @private
* @param {Object} tc - fixture case
* @param {Array} isuppz - 0-based support from `run`
*/
function assertSupport( tc, isuppz ) {
	const expected = tc.isuppz.map( function sub( v ) {
		return v - 1;
	});
	assert.deepStrictEqual( isuppz, expected, 'isuppz' );
}


// TESTS //

test( 'dlarrv is a function', function t() {
	assert.equal( typeof dlarrv, 'function' );
});

test( 'dlarrv: N = 1 (a single 1x1 block)', function t() {
	const tc = findCase( 'n1' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: N = 2', function t() {
	const tc = findCase( 'n2' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: N = 6, all eigenvectors', function t() {
	const tc = findCase( 'n6_all' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: N = 9, matrix split into blocks of sizes 3, 1, 5', function t() {
	const tc = findCase( 'n9_split' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: Wilkinson W21+ (close pairs of eigenvalues)', function t() {
	const tc = findCase( 'wilkinson21' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: two glued copies of W21+ (tight clusters, new representations)', function t() {
	const tc = findCase( 'glued_wilkinson' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: eigenvalues in a value range', function t() {
	const tc = findCase( 'n12_value' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: eigenvalues by index', function t() {
	const tc = findCase( 'n12_index' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: index range of W21+', function t() {
	const tc = findCase( 'wilkinson21_index' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a subset (dol > 0, dou < M-1) of the glued W21+ eigenvectors', function t() {
	const tc = findCase( 'glued_subset' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a subset on a split matrix (whole blocks outside dol:dou)', function t() {
	const tc = findCase( 'n9_subset' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a subset of the W21+ eigenvectors', function t() {
	const tc = findCase( 'wilkinson21_subset' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a value range that leaves a block without eigenvalues', function t() {
	const tc = findCase( 'n9_value_empty_block' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: rejected Rayleigh quotient corrections fall back to bisection, then a second step', function t() {
	const tc = findCase( 'rq_bisection' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a correction that shrinks the interval to bisection accuracy ends the iteration', function t() {
	const tc = findCase( 'rq_converged' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: bisection is forced after MAXITR corrections', function t() {
	const tc = findCase( 'rq_maxitr' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: returns -2 when dlarrf finds no new representation for a cluster', function t() {
	const tc = findCase( 'dlarrf_fails' );
	assert.equal( tc.info, -2 );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: the shift of a 1x1 block is added to its eigenvalue', function t() {
	const tc = findCase( 'n9_shifted_singleton' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: every eigenvalue in a tight pair (full cluster lists)', function t() {
	const names = [ 'pairs4', 'pairs4_subset', 'pairs8', 'pairs8_subset' ];
	let i;
	for ( i = 0; i < names.length; i++ ) {
		const tc = findCase( names[ i ] );
		assertMatches( tc, run( tc ) );
	}
});

test( 'dlarrv: poor eigenvalue approximations: the support of an eigenvector shrinks at its start', function t() {
	const tc = findCase( 'support_shrinks_start' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: poor eigenvalue approximations: the support of an eigenvector shrinks at its end', function t() {
	const tc = findCase( 'support_shrinks_end' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: random matrices with poor eigenvalue approximations (longer Rayleigh quotient iterations)', function t() {
	const cases = fixture.filter( function isPerturbed( tc ) {
		return /^perturbed/.test( tc.name );
	});
	let i;
	assert.equal( cases.length, 16 );
	for ( i = 0; i < cases.length; i++ ) {
		assertMatches( cases[ i ], run( cases[ i ] ) );
	}
});

test( 'dlarrv: random matrices of several kinds, all eigenvectors and subsets', function t() {
	const cases = fixture.filter( function isFuzz( tc ) {
		return /^fuzz/.test( tc.name );
	});
	let i;
	assert.equal( cases.length, 64 );
	for ( i = 0; i < cases.length; i++ ) {
		assertMatches( cases[ i ], run( cases[ i ] ) );
	}
});

test( 'dlarrv: wide Gershgorin bounds at the first or last row of a block set the spectral diameter', function t() {
	assertMatches( findCase( 'gers1' ), run( findCase( 'gers1' ) ) );
	assertMatches( findCase( 'gers2' ), run( findCase( 'gers2' ) ) );
});

test( 'dlarrv: a gap exactly at the cluster threshold separates the eigenvalues', function t() {
	const tc = findCase( 'gap_at_threshold' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: two blocks, the second above the first', function t() {
	const tc = findCase( 'ascending_blocks' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: tight pairs of negative eigenvalues', function t() {
	assertMatches( findCase( 'negative_pairs' ), run( findCase( 'negative_pairs' ) ) );
});

test( 'dlarrv: tight pairs of negative eigenvalues, the last eigenvector not wanted', function t() {
	assertMatches( findCase( 'negative_pairs_subset' ), run( findCase( 'negative_pairs_subset' ) ) );
});

test( 'dlarrv: a pair closer than the precision of a shift needs a second representation (two eigenvalues of W41+)', function t() {
	const tc = findCase( 'wilkinson41_top_pair' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a representation tree with one more level than M (a pair that is still a cluster after one new representation)', function t() {
	const tc = findCase( 'tree_depth_m' );
	assert.equal( tc.m, 2 );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a residual equal to TOL*GAP passes the strict convergence test (no Rayleigh quotient correction)', function t() {
	const tc = findCase( 'resid_at_threshold' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: a Rayleigh quotient correction equal to RQTOL*|LAMBDA| passes the strict convergence test (directly given representation)', function t() {
	const tc = findCase( 'rqcorr_at_threshold' );
	assert.equal( tc.w[ 0 ], 1.0 );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: an accepted correction that narrows the interval below RQTOL*|LAMBDA| ends the iteration (directly given representation)', function t() {
	const tc = findCase( 'rq_converged_direct' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: an accepted correction landing exactly on LAMBDA = 1 with RIGHT - LEFT = RQTOL*|LAMBDA| does not end the iteration (strict <; directly given representation)', function t() {
	const tc = findCase( 'rq_interval_at_threshold' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: the second step (STP2II) of one eigenvector does not carry over to the next (directly given representation, NaN-guarded transform)', function t() {
	const tc = findCase( 'stp2ii_reset' );
	assertMatches( tc, run( tc ) );
});

test( 'dlarrv: support shrinking at its start or end in a block after the first', function t() {
	assertMatches( findCase( 'support_shrinks_start_second_block' ), run( findCase( 'support_shrinks_start_second_block' ) ) );
	assertMatches( findCase( 'support_shrinks_end_second_block' ), run( findCase( 'support_shrinks_end_second_block' ) ) );
});

test( 'dlarrv: random cases that reach rarely taken branches', function t() {
	const names = [ 'p4_5_0_0_i', 'p1_5_2_0_s', 'p2_11_2_0', 'p2_11_2_0_second_block', 'p4_3_1_0_i', 'p4_3_0_1', 'p1_8_0_0_i' ];
	let tc;
	let i;
	for ( i = 0; i < names.length; i++ ) {
		tc = findCase( names[ i ] );
		assertMatches( tc, run( tc ) );
	}
});

test( 'dlarrv: non-unit strides, offsets and row-major Z give the same results', function t() {
	const names = [ 'n9_split', 'glued_wilkinson', 'glued_subset', 'n12_index', 'rq_bisection', 'rq_converged', 'rq_maxitr', 'pairs4', 'pairs4_subset', 'negative_pairs', 'ascending_blocks' ];
	let i;
	for ( i = 0; i < names.length; i++ ) {
		const tc = findCase( names[ i ] );
		assertMatches( tc, run( tc, {
			'stride': 2,
			'offset': 3,
			'ldz': tc.n + 2
		}));
		assertMatches( tc, run( tc, {
			'stride': 3,
			'offset': 1,
			'rowMajor': true,
			'ldz': tc.m + 1
		}));
	}
});

test( 'dlarrv: quick return when N = 0 or M = 0', function t() {
	const d = new Float64Array( [ 5.0 ] );
	const Z = new Float64Array( [ 7.0 ] );
	const ISUPPZ = new Int32Array( [ 9, 9 ] );
	let info = dlarrv( 0, 0.0, 0.0, d, 1, 0, new Float64Array( 1 ), 1, 0, 1.0e-300, new Int32Array( 1 ), 1, 0, 0, 0, -1, MINRGP, 1.0e-8, 1.0e-8, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Float64Array( 2 ), 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, 0 );
	info = dlarrv( 1, 0.0, 0.0, d, 1, 0, new Float64Array( 1 ), 1, 0, 1.0e-300, new Int32Array( 1 ), 1, 0, 0, 0, -1, MINRGP, 1.0e-8, 1.0e-8, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Float64Array( 2 ), 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 12 ), 1, 0, new Int32Array( 7 ), 1, 0 );
	assert.equal( info, 0 );
	assert.equal( Z[ 0 ], 7.0 );
	assert.equal( d[ 0 ], 5.0 );
	assert.deepStrictEqual( Array.from( ISUPPZ ), [ 9, 9 ] );

	// N = 0 returns before reading the eigenvalue arrays, whatever M is:
	const w = new Float64Array( [ 3.0 ] );
	info = dlarrv( 0, 0.0, 0.0, d, 1, 0, new Float64Array( [ 2.0 ] ), 1, 0, 1.0e-300, new Int32Array( 1 ), 1, 0, 1, 0, 0, MINRGP, 1.0e-8, 1.0e-8, w, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Float64Array( 2 ), 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, 0 );
	assert.equal( w[ 0 ], 3.0 );
	assert.equal( Z[ 0 ], 7.0 );
	assert.deepStrictEqual( Array.from( ISUPPZ ), [ 9, 9 ] );
});

test( 'dlarrv: throws RangeError on non-unit workspace strides', function t() {
	const tc = findCase( 'n2' );
	assert.throws( function bad() {
		dlarrv( 2, tc.vl, tc.vu, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, tc.pivmin, new Int32Array( 2 ), 1, 0, 2, 0, 1, MINRGP, tc.rtol1, tc.rtol2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Int32Array( 4 ), 1, 0, new Float64Array( 48 ), 2, 0, new Int32Array( 14 ), 1, 0 );
	}, RangeError );
	assert.throws( function bad() {
		dlarrv( 2, tc.vl, tc.vu, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, tc.pivmin, new Int32Array( 2 ), 1, 0, 2, 0, 1, MINRGP, tc.rtol1, tc.rtol2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Int32Array( 4 ), 1, 0, new Float64Array( 24 ), 1, 0, new Int32Array( 28 ), 2, 0 );
	}, RangeError );
});

test( 'dlarrv: throws RangeError on a short workspace', function t() {
	const tc = findCase( 'n2' );
	assert.throws( function bad() {
		dlarrv( 2, tc.vl, tc.vu, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, tc.pivmin, new Int32Array( 2 ), 1, 0, 2, 0, 1, MINRGP, tc.rtol1, tc.rtol2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Int32Array( 4 ), 1, 0, new Float64Array( 23 ), 1, 0, new Int32Array( 14 ), 1, 0 );
	}, RangeError );
	assert.throws( function bad() {
		dlarrv( 2, tc.vl, tc.vu, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, tc.pivmin, new Int32Array( 2 ), 1, 0, 2, 0, 1, MINRGP, tc.rtol1, tc.rtol2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Int32Array( 4 ), 1, 0, new Float64Array( 24 ), 1, 0, new Int32Array( 13 ), 1, 0 );
	}, RangeError );
});
