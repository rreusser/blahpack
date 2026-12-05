/**
* Property-based validation for zlarft, following the /blahpack-validate process.
*
* Step 0 classification: `z` -> complex scalar; `larft` -> triangular factor of a
* block reflector -> structural identity of the compact-WY form.
*
* For each DIRECT x STOREV combination, the logical reflector matrix Y (N-by-K,
* column i = v_i, with its implicit unit and zero entries; row-wise storage
* holds v_iᴴ in row i of V) and tau_i (chosen so
* every H(i) = I - tau_i v_i v_iᴴ is unitary) define H = H(1)...H(K) (forward)
* or H(K)...H(1) (backward). The routine must return T with H = I - Y T Yᴴ. The
* stored unit diagonal and the unused triangle of V are NaN, so any read of them
* fails the check. LAPACK 3.12.1 forms T by a recursive split of K; the (N,K)
* sweep reaches several recursion levels.
*/

import test from 'node:test';

import { RNG, scalar as S, logical, schemes, check, layoutInvariant } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import zlarft from './../lib/strided.js';

const sc = S.complex;
const LogicalMatrix = logical.LogicalMatrix;
const ALL_LAYOUTS = schemes.dense.layouts();
const PAIRS = [ [ 1, 1 ], [ 4, 1 ], [ 2, 2 ], [ 3, 2 ], [ 5, 3 ], [ 5, 5 ], [ 9, 5 ], [ 11, 8 ], [ 17, 13 ], [ 40, 33 ], [ 64, 16 ] ];
const COMBOS = [ [ 'forward', 'columnwise' ], [ 'forward', 'rowwise' ], [ 'backward', 'columnwise' ], [ 'backward', 'rowwise' ] ];
const NAN = ( sc.name === 'complex' ) ? { 're': NaN, 'im': NaN } : NaN;


// HELPERS //

// Logical reflectors Y (N-by-K) with implicit entries, and their stored form (NaN where unused).
function makeReflectors( rng, direct, storev, N, K ) {
	const colv = ( storev === 'columnwise' );
	const G = logical.general( sc, rng, N, K );
	const Y = new LogicalMatrix( sc, N, K );
	const Vs = new LogicalMatrix( sc, colv ? N : K, colv ? K : N );
	let d, i, j, y, s;
	for ( j = 0; j < K; j++ ) {
		d = ( direct === 'forward' ) ? j : N - K + j;
		for ( i = 0; i < N; i++ ) {
			if ( i === d ) {
				y = sc.one;
				s = NAN;
			} else if ( ( direct === 'forward' && i < d ) || ( direct === 'backward' && i > d ) ) {
				y = sc.zero;
				s = NAN;
			} else {
				y = G.get( i, j );
				s = y;
			}
			Y.set( i, j, y );
			if ( colv ) {
				Vs.set( i, j, s );
			} else {
				// Row-wise storage holds v_iᴴ in row i (H = I - Vᴴ T V):
				Vs.set( j, i, ( s === NAN ) ? s : sc.conj( s ) );
			}
		}
	}
	return { 'Y': Y, 'Vs': Vs };
}

// tau_i making H(i) unitary: tau = (2 cos(phi) / ||v||^2) e^{i phi} (phi = 0 for real).
function makeTau( rng, Y ) {
	const tau = [];
	let phi, nrm, c, i, j;
	for ( j = 0; j < Y.cols; j++ ) {
		nrm = 0.0;
		for ( i = 0; i < Y.rows; i++ ) {
			nrm += sc.abs( Y.get( i, j ) ) ** 2;
		}
		if ( sc.name === 'complex' ) {
			phi = ( 2.0 * rng.uniform() ) - 1.0;
			c = 2.0 * Math.cos( phi ) / nrm;
			tau.push( { 're': c * Math.cos( phi ), 'im': c * Math.sin( phi ) } );
		} else {
			tau.push( 2.0 / nrm );
		}
	}
	return tau;
}

// Explicit product of the reflectors in the order DIRECT gives.
function product( Y, tau, direct ) {
	const N = Y.rows;
	const K = Y.cols;
	const P = new LogicalMatrix( sc, N, N );
	let w, s, r, c, a, k;
	for ( c = 0; c < N; c++ ) {
		P.set( c, c, sc.one );
	}
	for ( k = 0; k < K; k++ ) {
		a = ( direct === 'forward' ) ? k : K - 1 - k;

		// P := P - tau_a (P v_a) v_aᴴ
		for ( r = 0; r < N; r++ ) {
			w = sc.zero;
			for ( c = 0; c < N; c++ ) {
				w = sc.add( w, sc.mul( P.get( r, c ), Y.get( c, a ) ) );
			}
			s = sc.mul( tau[ a ], w );
			for ( c = 0; c < N; c++ ) {
				P.set( r, c, sc.sub( P.get( r, c ), sc.mul( s, sc.conj( Y.get( c, a ) ) ) ) );
			}
		}
	}
	return P;
}

// I - Y T Yᴴ using only the referenced triangle of T.
function compactWY( Y, Tread, direct ) {
	const N = Y.rows;
	const K = Y.cols;
	const W = new LogicalMatrix( sc, N, N );
	let s, r, c, p, q, inT;
	for ( r = 0; r < N; r++ ) {
		for ( c = 0; c < N; c++ ) {
			s = ( r === c ) ? sc.one : sc.zero;
			for ( p = 0; p < K; p++ ) {
				for ( q = 0; q < K; q++ ) {
					inT = ( direct === 'forward' ) ? ( p <= q ) : ( p >= q );
					if ( inT ) {
						s = sc.sub( s, sc.mul( sc.mul( Y.get( r, p ), Tread( p, q ) ), sc.conj( Y.get( c, q ) ) ) );
					}
				}
			}
			W.set( r, c, s );
		}
	}
	return W;
}

function allocT( K, layout ) {
	const A = schemes.denseAlloc( sc, K, K, layout );
	return {
		'data': A.data,
		'args': [ A.s1, A.s2, A.offset ],
		'read': function read( i, j ) {
			return sc.read( A.data, A.addr( i, j ) );
		}
	};
}

function allocTau( tau ) {
	const data = sc.alloc( tau.length );
	let i;
	for ( i = 0; i < tau.length; i++ ) {
		sc.write( data, i, tau[ i ] );
	}
	return data;
}

function flattenT( Tread, K, direct ) {
	const out = [];
	let comp, a, b, k;
	for ( b = 0; b < K; b++ ) {
		for ( a = 0; a < K; a++ ) {
			if ( ( direct === 'forward' ) ? ( a <= b ) : ( a >= b ) ) {
				comp = sc.components( Tread( a, b ) );
				for ( k = 0; k < comp.length; k++ ) {
					out.push( comp[ k ] );
				}
			}
		}
	}
	return out;
}

function run( direct, storev, N, K, layout, tlayout, seed ) {
	const rng = new RNG( seed );
	const R = makeReflectors( rng, direct, storev, N, K );
	const tau = makeTau( rng, R.Y );
	const Vr = schemes.dense.realize( sc, R.Vs, { 'part': 'full' }, layout );
	const Tr = allocT( K, tlayout );
	zlarft( direct, storev, N, K, Vr.data, Vr.args[ 0 ], Vr.args[ 1 ], Vr.args[ 2 ], allocTau( tau ), 1, 0, Tr.data, Tr.args[ 0 ], Tr.args[ 1 ], Tr.args[ 2 ] );
	return { 'Y': R.Y, 'tau': tau, 'T': Tr };
}


// TESTS //

test( 'zlarft: H(1)...H(K) = I - Y*T*Yᴴ (DIRECT x STOREV x (N,K) sweep x all layouts)', function t() {
	COMBOS.forEach( function eachCombo( cb ) {
		PAIRS.forEach( function eachPair( pr ) {
			ALL_LAYOUTS.forEach( function eachLayout( layout, li ) {
				const N = pr[ 0 ];
				const K = pr[ 1 ];
				const out = run( cb[ 0 ], cb[ 1 ], N, K, layout, ALL_LAYOUTS[ ( li + 1 ) % ALL_LAYOUTS.length ], 0x500 + ( N * 1000 ) + K );
				const label = 'zlarft ' + cb.join( '/' ) + ' N=' + N + ' K=' + K + ' layout=' + li;
				const H = product( out.Y, out.tau, cb[ 0 ] );
				const W = compactWY( out.Y, out.T.read, cb[ 0 ] );
				checked( 'zlarft', 'structural', function check1() {
					check.assertReconstruct( sc, W, H, { 'label': label, 'factor': 100 } );
				} );
			} );
		} );
	} );
} );

test( 'zlarft: T is bit-exact across storage layouts of V and T', function t() {
	COMBOS.forEach( function eachCombo( cb ) {
		checked( 'zlarft', 'layout-invariance', function run1() {
			layoutInvariant( ALL_LAYOUTS, function build( layout, i ) {
				const out = run( cb[ 0 ], cb[ 1 ], 29, 21, layout, ALL_LAYOUTS[ ( i + 3 ) % ALL_LAYOUTS.length ], 0xBEEF );
				return flattenT( out.T.read, 21, cb[ 0 ] );
			}, { 'label': 'zlarft layout invariance ' + cb.join( '/' ) } );
		} );
	} );
} );
