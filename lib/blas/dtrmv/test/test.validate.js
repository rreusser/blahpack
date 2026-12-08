/**
* Property-based validation for dtrmv, following the /blahpack-validate process.
*
* Step 0 classification: `d` -> real scalar; `tr` -> dense triangular
* (schemes.dense, logical.triangular); `mv` (matrix-vector) -> residual property
* `x := op(A)*x` against the independent matvec oracle.
*/

import test from 'node:test';

// from lib/<pkg>/base/<routine>/test/ the repo root is five levels up:
import { RNG, scalar as S, logical, schemes, ref, check, layoutInvariant, SIZES } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import dtrmv from './../lib/strided.js';

const sc = S.real; // d-routine
const LogicalMatrix = logical.LogicalMatrix;

const UPLO = [ 'upper', 'lower' ];
const DIAG = [ 'non-unit', 'unit' ];

// trans flag -> reference transpose code.
const TRANS = [
	[ 'no-transpose', 'n' ],
	[ 'transpose', 't' ],
	[ 'conjugate-transpose', 'c' ]
];

// Scaled residual assertion mirroring test.harness.js dspmv / dgemv.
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

// Steps 2a-5: residual over uplo x trans x diag x N sweep (incl N=0,1).
test( 'dtrmv: triangular matrix-vector residual (uplo x trans x diag x N sweep)', function t() {
	UPLO.forEach( function eachUplo( uplo ) {
		TRANS.forEach( function eachTrans( tr ) {
			const trans = tr[ 0 ];
			const code = tr[ 1 ];
			DIAG.forEach( function eachDiag( diag ) {
				const unit = ( diag === 'unit' );
				SIZES.forEach( function eachN( N ) {
					const rng = new RNG( 0x100 + N );
					const A = logical.triangular( sc, rng, N, { 'uplo': uplo, 'unit': unit } );
					const x = [];
					let i;
					for ( i = 0; i < N; i++ ) {
						x.push( sc.random( rng ) );
					}
					const R = schemes.dense.realize( sc, A, { 'part': uplo, 'unit': unit }, schemes.dense.layouts()[ 0 ] );
					const X = schemes.realizeVector( sc, x, { 'stride': 1 } );
					dtrmv( uplo, trans, diag, N, R.data, R.args[ 0 ], R.args[ 1 ], R.args[ 2 ], X.data, X.args[ 0 ], X.args[ 1 ] );
					const expected = ref.matvec( sc, A, x, { 'trans': code } );
					const got = [];
					for ( i = 0; i < N; i++ ) {
						got.push( X.read( i ) );
					}
					checked( 'dtrmv', 'residual', function run() {
						assertResidual( got, expected, 'dtrmv '+uplo+' '+trans+' '+diag+' N='+N, N );
					});
				});
			});
		});
	});
});

// Step 3: layout-invariance fuzz — output bit-exact across A layouts and
// strided/negative x vectors. The kernel picks the dot or the axpy form by
// which folded stride is smaller, and both sum in the reference's order
// (ticket 0133), so every layout gives the same bits.
test( 'dtrmv: output is bit-exact across storage layouts', function t() {
	const N = 9;
	const SEED = 0xF11E;
	const vLayouts = schemes.vectorLayouts();
	UPLO.forEach( function eachUplo( uplo ) {
		TRANS.forEach( function eachTrans( tr ) {
			const trans = tr[ 0 ];
			DIAG.forEach( function eachDiag( diag ) {
				const unit = ( diag === 'unit' );
				const aLayouts = schemes.dense.layouts();
				checked( 'dtrmv', 'layout-invariance', function run() {
					layoutInvariant( aLayouts, function build( aL, idx ) {
						const rng = new RNG( SEED ); // identical values every variant
						const A = logical.triangular( sc, rng, N, { 'uplo': uplo, 'unit': unit } );
						const x = [];
						let i;
						for ( i = 0; i < N; i++ ) {
							x.push( sc.random( rng ) );
						}
						const R = schemes.dense.realize( sc, A, { 'part': uplo, 'unit': unit }, aL );
						const vL = vLayouts[ idx % vLayouts.length ];
						const X = schemes.realizeVector( sc, x, vL );
						dtrmv( uplo, trans, diag, N, R.data, R.args[ 0 ], R.args[ 1 ], R.args[ 2 ], X.data, X.args[ 0 ], X.args[ 1 ] );
						const out = new LogicalMatrix( sc, N, 1 );
						for ( i = 0; i < N; i++ ) {
							out.set( i, 0, X.read( i ) );
						}
						return check.flattenLogical( sc, out );
					}, { 'label': 'dtrmv '+uplo+' '+trans+' '+diag+' layout invariance' } );
				});
			});
		});
	});
});
