/**
* Property-based validation for dsymv, following the /blahpack-validate process.
*
* Step 0 classification: `d` -> real scalar; `sy` -> symmetric matrix, one
* triangle stored in the dense scheme (schemes.dense with { part: uplo },
* logical.symmetric); `mv` (matrix-vector) -> residual property
* `y = alpha*A*x + beta*y` against the independent matvec oracle over the FULL
* symmetric matrix.
*/

import test from 'node:test';

// from lib/<pkg>/base/<routine>/test/ the repo root is five levels up:
import { RNG, scalar as S, logical, schemes, ref, check, layoutInvariant, SIZES } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import dsymv from './../lib/strided.js';

const sc = S.real; // d-routine
const LogicalMatrix = logical.LogicalMatrix;

// Scaled residual assertion mirroring test.harness.js dspmv.
function assertResidual( got, expected, label, n ) {
	check.assertFinite( sc, got, label+' output' );
	const errC = [];
	const scC = [];
	let i;
	for ( i = 0; i < got.length; i++ ) {
		sc.components( sc.sub( got[ i ], expected[ i ] ) ).forEach( function p( v ) { errC.push( v * v ); } );
		sc.components( expected[ i ] ).forEach( function p( v ) { scC.push( v * v ); } );
	}
	const err = Math.sqrt( errC.reduce( function s( a, b ) { return a + b; }, 0 ) );
	const scl = Math.sqrt( scC.reduce( function s( a, b ) { return a + b; }, 0 ) );
	check.assertScaled( err, scl, check.tol( n, 20 ), label );
}

// Steps 2-3-5: residual over uplo x N size sweep (incl N=0,1), with random
// alpha,beta plus the beta=0 and beta=1 corner cases.
test( 'dsymv: symmetric matrix-vector residual (uplo x N sweep)', function t() {
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
		SIZES.forEach( function eachN( N ) {
			const rng = new RNG( 0x300 + N );
			const A = logical.symmetric( sc, rng, N );
			const x = [];
			const y = [];
			let i;
			for ( i = 0; i < N; i++ ) {
				x.push( sc.random( rng ) );
			}
			for ( i = 0; i < N; i++ ) {
				y.push( sc.random( rng ) );
			}
			const betaCases = [ sc.random( rng ), sc.zero, sc.one ];
			betaCases.forEach( function eachBeta( beta ) {
				const alpha = sc.random( rng );
				const R = schemes.dense.realize( sc, A, { 'part': uplo }, schemes.dense.layouts()[ 0 ] );
				const X = schemes.realizeVector( sc, x, { 'stride': 1 } );
				const Y = schemes.realizeVector( sc, y, { 'stride': 1 } );
				dsymv( uplo, N, sc.apiScalar( alpha ), R.data, R.args[ 0 ], R.args[ 1 ], R.args[ 2 ], X.data, X.args[ 0 ], X.args[ 1 ], sc.apiScalar( beta ), Y.data, Y.args[ 0 ], Y.args[ 1 ] );
				const ax = ref.matvec( sc, A, x );
				const expected = [];
				const got = [];
				for ( i = 0; i < N; i++ ) {
					expected.push( sc.add( sc.mul( alpha, ax[ i ] ), sc.mul( beta, y[ i ] ) ) );
					got.push( Y.read( i ) );
				}
				checked( 'dsymv', 'residual', function run() {
					assertResidual( got, expected, 'dsymv '+uplo+' N='+N, N );
				});
			});
		});
	});
});

// The kernel keeps the reference's order of operations for both uplo values
// in every layout (ticket 0133), so output is bit-exact across all storage
// layouts. From N = 128 a row-major A is walked along its rows (see
// lib/base.js), so N = 130 compares that walk with the column walk.

// Step 4: layout-invariance fuzz — output bit-exact across A layouts and
// strided/negative x,y vectors.
test( 'dsymv: output is bit-exact across storage layouts', function t() {
	const SEED = 0xD51;
	const vLayouts = schemes.vectorLayouts();
	const aLayouts = schemes.dense.layouts();
	[ 9, 130 ].forEach( function eachN( n ) {
		[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
			checked( 'dsymv', 'layout-invariance', function run() {
				layoutInvariant( aLayouts, function build( aL, idx ) {
					const rng = new RNG( SEED ); // identical values every variant
					const A = logical.symmetric( sc, rng, n );
					const x = [];
					const y = [];
					let i;
					for ( i = 0; i < n; i++ ) {
						x.push( sc.random( rng ) );
					}
					for ( i = 0; i < n; i++ ) {
						y.push( sc.random( rng ) );
					}
					const alpha = sc.random( rng );
					const beta = sc.random( rng );
					const R = schemes.dense.realize( sc, A, { 'part': uplo }, aL );
					const vL = vLayouts[ idx % vLayouts.length ];
					const X = schemes.realizeVector( sc, x, vL );
					const Y = schemes.realizeVector( sc, y, vL );
					dsymv( uplo, n, sc.apiScalar( alpha ), R.data, R.args[ 0 ], R.args[ 1 ], R.args[ 2 ], X.data, X.args[ 0 ], X.args[ 1 ], sc.apiScalar( beta ), Y.data, Y.args[ 0 ], Y.args[ 1 ] );
					const out = new LogicalMatrix( sc, n, 1 );
					for ( i = 0; i < n; i++ ) {
						out.set( i, 0, Y.read( i ) );
					}
					return check.flattenLogical( sc, out );
				}, { 'label': 'dsymv '+uplo+' N='+n+' layout invariance' } );
			});
		});
	});
});
