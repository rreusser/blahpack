/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
* Property-based validation for dgemmtr, following the /blahpack-validate process.
*
* Step 0 classification: `d` -> real scalar; `gemmtr` -> general A and B
* (schemes.dense, logical.general) and an N-by-N C of which only the `uplo`
* triangle is referenced (dense, part = uplo: the other triangle is poisoned).
* Property: residual against an independent matmul oracle,
*   C(tri) = alpha*op(A)*op(B) + beta*C0(tri),
* and the poisoned opposite triangle must still be poison (never written).
*/

/* eslint-disable max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { RNG, scalar as S, logical, schemes, ref, check, layoutInvariant } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import dgemmtr from './../lib/strided.js';


// VARIABLES //

const sc = S.real;
const LogicalMatrix = logical.LogicalMatrix;

// Accepted flag strings -> reference transpose code:
const FLAGS = [
	[ 'no-transpose', 'n' ],
	[ 'transpose', 't' ]
];

// (N,K) pairs: square, K < N, K > N, and the N = 0 / K = 0 edges.
const PAIRS = [
	[ 1, 1 ],
	[ 2, 3 ],
	[ 4, 2 ],
	[ 5, 5 ],
	[ 7, 9 ],
	[ 9, 4 ],
	[ 0, 3 ],
	[ 4, 0 ]
];

// alpha/beta combinations: general, beta = 0, beta = 1, alpha = 0 (with beta general and zero).
const COMBOS = [ 'gg', 'g0', 'g1', '0g', '00' ];


// FUNCTIONS //

/**
* Returns the stored shape of a K-or-N operand.
*
* @private
* @param {string} code - transpose code
* @param {NonNegativeInteger} r - rows of op(X)
* @param {NonNegativeInteger} c - columns of op(X)
* @returns {Array<integer>} shape
*/
function shape( code, r, c ) {
	return ( code === 'n' ) ? [ r, c ] : [ c, r ];
}

/**
* Resolves an alpha/beta spec ('g' random | '0' zero | '1' one) to a value.
*
* @private
* @param {string} spec - spec
* @param {RNG} rng - generator
* @returns {*} scalar
*/
function scalarSpec( spec, rng ) {
	if ( spec === '0' ) {
		return sc.zero;
	}
	if ( spec === '1' ) {
		return sc.one;
	}
	return sc.random( rng );
}

/**
* Whether (i,j) lies in the referenced triangle.
*
* @private
* @param {string} uplo - triangle
* @param {integer} i - row
* @param {integer} j - column
* @returns {boolean} result
*/
function inTri( uplo, i, j ) {
	return ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
}

/**
* Reads the uplo triangle of C (the other triangle as zero).
*
* @private
* @param {Object} R - realized storage
* @param {NonNegativeInteger} n - order
* @param {string} uplo - triangle
* @returns {LogicalMatrix} triangle
*/
function readTri( R, n, uplo ) {
	const C = new LogicalMatrix( sc, n, n );
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < n; i++ ) {
			C.set( i, j, ( inTri( uplo, i, j ) ) ? R.read( i, j ) : sc.zero );
		}
	}
	return C;
}


// TESTS //

test( 'dgemmtr: C(tri) = alpha*op(A)*op(B) + beta*C(tri), other triangle untouched (uplo x transa x transb x sizes x scalars)', function t() {
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo, ui ) {
		FLAGS.forEach( function eachA( fa, ti ) {
			FLAGS.forEach( function eachB( fb, tj ) {
				PAIRS.forEach( function eachPair( pr ) {
					const n = pr[ 0 ];
					const k = pr[ 1 ];
					const rng = new RNG( 0x200 + ( ( ( n * 10 ) + k ) * 32 ) + ( ui * 16 ) + ( ti * 4 ) + tj );
					const sa = shape( fa[ 1 ], n, k );
					const sb = shape( fb[ 1 ], k, n );
					const A = logical.general( sc, rng, sa[ 0 ], sa[ 1 ] );
					const B = logical.general( sc, rng, sb[ 0 ], sb[ 1 ] );
					const C0 = logical.general( sc, rng, n, n );
					const P = ref.matmul( sc, A, B, { 'transa': fa[ 1 ], 'transb': fb[ 1 ] } );
					COMBOS.forEach( function eachCombo( combo ) {
						const alpha = scalarSpec( combo[ 0 ], rng );
						const beta = scalarSpec( combo[ 1 ], rng );
						const layout = schemes.dense.layouts()[ 0 ];
						const RA = schemes.dense.realize( sc, A, { 'part': 'full' }, layout );
						const RB = schemes.dense.realize( sc, B, { 'part': 'full' }, layout );
						const RC = schemes.dense.realize( sc, C0, { 'part': uplo }, layout );
						dgemmtr( uplo, fa[ 0 ], fb[ 0 ], n, k, sc.apiScalar( alpha ), RA.data, RA.args[ 0 ], RA.args[ 1 ], RA.args[ 2 ], RB.data, RB.args[ 0 ], RB.args[ 1 ], RB.args[ 2 ], sc.apiScalar( beta ), RC.data, RC.args[ 0 ], RC.args[ 1 ], RC.args[ 2 ] );
						const expected = new LogicalMatrix( sc, n, n );
						let i;
						let j;
						for ( j = 0; j < n; j++ ) {
							for ( i = 0; i < n; i++ ) {
								if ( inTri( uplo, i, j ) ) {
									expected.set( i, j, sc.add( sc.mul( alpha, P.get( i, j ) ), sc.mul( beta, C0.get( i, j ) ) ) );
								} else {
									expected.set( i, j, sc.zero );
									assert.ok( Number.isNaN( RC.read( i, j ) ), 'opposite triangle stays poisoned' );
								}
							}
						}
						const label = 'dgemmtr ' + uplo + ' ' + fa[ 1 ] + fb[ 1 ] + ' n=' + n + ' k=' + k + ' ' + combo;
						checked( 'dgemmtr', 'residual', function run() {
							check.assertReconstruct( sc, readTri( RC, n, uplo ), expected, { 'label': label } );
						});
					});
				});
			});
		});
	});
});

test( 'dgemmtr: bit-exact across storage layouts', function t() {
	const n = 7;
	const k = 5;
	const layouts = schemes.dense.layouts();
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
		[ [ 'no-transpose', 'no-transpose' ], [ 'transpose', 'no-transpose' ], [ 'no-transpose', 'transpose' ], [ 'transpose', 'transpose' ] ].forEach( function eachCombo( fc ) {
			const ca = ( fc[ 0 ] === 'no-transpose' ) ? 'n' : 't';
			const cb = ( fc[ 1 ] === 'no-transpose' ) ? 'n' : 't';
			checked( 'dgemmtr', 'layout-invariance', function run() {
				layoutInvariant( layouts, function build( layout, idx ) {
					const rng = new RNG( 0xF00D );
					const sa = shape( ca, n, k );
					const sb = shape( cb, k, n );
					const A = logical.general( sc, rng, sa[ 0 ], sa[ 1 ] );
					const B = logical.general( sc, rng, sb[ 0 ], sb[ 1 ] );
					const C0 = logical.general( sc, rng, n, n );
					const alpha = sc.random( rng );
					const beta = sc.random( rng );
					const RA = schemes.dense.realize( sc, A, { 'part': 'full' }, layout );
					const RB = schemes.dense.realize( sc, B, { 'part': 'full' }, layouts[ ( idx + 1 ) % layouts.length ] );
					const RC = schemes.dense.realize( sc, C0, { 'part': uplo }, layouts[ ( idx + 2 ) % layouts.length ] );
					dgemmtr( uplo, fc[ 0 ], fc[ 1 ], n, k, sc.apiScalar( alpha ), RA.data, RA.args[ 0 ], RA.args[ 1 ], RA.args[ 2 ], RB.data, RB.args[ 0 ], RB.args[ 1 ], RB.args[ 2 ], sc.apiScalar( beta ), RC.data, RC.args[ 0 ], RC.args[ 1 ], RC.args[ 2 ] );
					return check.flattenLogical( sc, readTri( RC, n, uplo ) );
				}, { 'label': 'dgemmtr ' + uplo + ' ' + ca + cb + ' layout invariance' } );
			});
		});
	});
});
