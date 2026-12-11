#!/usr/bin/env node
// Benchmarks for ticket 0164: the routines that indexed through nested
// 1-based accessor closures (dlaqr0/2/4/5, dtrexc, dlaexc, dlansf, zlansf,
// dsapps), each reached the way a caller reaches it.
//
// Prints, for each case, the median time per call and a hash of every output
// array, so two trees can be compared for speed and for bit-identical results.
//
// Usage:
//   node bench/bench-accessors-0164.mjs [--root <dir>] [--only <case>] [--json]
//
// --root points at a directory holding a lib/ tree (default: this repo), so a
// snapshot of an older lib/ can be timed against the working tree:
//   node bench/bench-accessors-0164.mjs --compare <dir> [--runs 5]
// alternates fresh processes over the two trees and reports both medians.

import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';

var HERE = path.dirname( fileURLToPath( import.meta.url ) );
var REPO = path.resolve( HERE, '..' );

var argv = process.argv.slice( 2 );
var ROOT = REPO;
var ONLY = null;
var JSON_OUT = false;
var COMPARE = null;
var RUNS = 5;
var i;
for ( i = 0; i < argv.length; i++ ) {
	if ( argv[ i ] === '--root' ) {
		ROOT = path.resolve( argv[ ++i ] );
	} else if ( argv[ i ] === '--only' ) {
		ONLY = argv[ ++i ];
	} else if ( argv[ i ] === '--json' ) {
		JSON_OUT = true;
	} else if ( argv[ i ] === '--compare' ) {
		COMPARE = path.resolve( argv[ ++i ] );
	} else if ( argv[ i ] === '--runs' ) {
		RUNS = parseInt( argv[ ++i ], 10 );
	}
}

if ( COMPARE ) {
	compare();
} else {
	await run();
}

// COMPARE //

function median( a ) {
	var s = a.slice().sort( function cmp( x, y ) {
		return x - y;
	});
	var m = s.length >> 1;
	return ( s.length % 2 ) ? s[ m ] : ( s[ m - 1 ] + s[ m ] ) / 2;
}

function once( root ) {
	var args = [ fileURLToPath( import.meta.url ), '--root', root, '--json' ];
	var r;
	if ( ONLY ) {
		args.push( '--only', ONLY );
	}
	r = spawnSync( process.execPath, args, { 'encoding': 'utf8' } );
	if ( r.status !== 0 ) {
		throw new Error( r.stderr );
	}
	return JSON.parse( r.stdout );
}

function compare() {
	var trees = { 'before': COMPARE, 'after': REPO };
	var times = { 'before': {}, 'after': {} };
	var hashes = { 'before': {}, 'after': {} };
	var names = [];
	var res;
	var k;
	var n;
	var r;
	for ( r = 0; r < RUNS; r++ ) {
		for ( k of ( r % 2 ) ? [ 'after', 'before' ] : [ 'before', 'after' ] ) {
			res = once( trees[ k ] );
			for ( n of res ) {
				if ( !times[ k ][ n.name ] ) {
					times[ k ][ n.name ] = [];
					if ( k === 'before' ) {
						names.push( n.name );
					}
				}
				times[ k ][ n.name ].push( n.ms );
				hashes[ k ][ n.name ] = n.hash;
			}
		}
	}
	console.log( '| case | before (ms) | after (ms) | after / before | outputs |' );
	console.log( '|---|---:|---:|---:|---|' );
	for ( n of names ) {
		var b = median( times.before[ n ] );
		var a = median( times.after[ n ] );
		console.log( '| ' + n + ' | ' + b.toFixed( 3 ) + ' | ' + a.toFixed( 3 ) + ' | ' + ( a / b ).toFixed( 2 ) + ' | ' + ( ( hashes.before[ n ] === hashes.after[ n ] ) ? 'identical' : 'DIFFER' ) + ' |' );
	}
}

// RUN //

async function load( pkg, name ) {
	var url = pathToFileURL( path.join( ROOT, 'lib', pkg, name, 'lib', 'base.js' ) ).href;
	return ( await import( url ) ).default;
}

function rng( seed ) {
	var s = seed >>> 0;
	return function next() {
		// Mulberry32
		var t;
		s = ( s + 0x6D2B79F5 ) >>> 0;
		t = s;
		t = Math.imul( t ^ ( t >>> 15 ), t | 1 );
		t ^= t + Math.imul( t ^ ( t >>> 7 ), t | 61 );
		return ( ( ( t ^ ( t >>> 14 ) ) >>> 0 ) / 4294967296 * 2 ) - 1;
	};
}

function hashOf( arrays ) {
	var h = createHash( 'sha256' );
	var a;
	for ( a of arrays ) {
		h.update( new Uint8Array( a.buffer, a.byteOffset, a.byteLength ) );
	}
	return h.digest( 'hex' ).slice( 0, 16 );
}

// Time `fn` (which must restore its own inputs) for at least `budget` ms after
// a warm-up, and return the median of per-batch means.
function time( fn, budget ) {
	var samples = [];
	var reps = 1;
	var t0;
	var dt;
	var j;
	var end;
	t0 = performance.now();
	while ( performance.now() - t0 < budget / 2 ) {
		fn();
	}
	t0 = performance.now();
	fn();
	dt = performance.now() - t0;
	reps = Math.max( 1, Math.floor( 20 / Math.max( dt, 1e-3 ) ) );
	end = performance.now() + budget;
	while ( performance.now() < end || samples.length < 5 ) {
		t0 = performance.now();
		for ( j = 0; j < reps; j++ ) {
			fn();
		}
		samples.push( ( performance.now() - t0 ) / reps );
	}
	return median( samples );
}

function hessenberg( N, seed ) {
	var r = rng( seed );
	var H = new Float64Array( N * N );
	var c;
	var rr;
	for ( c = 0; c < N; c++ ) {
		for ( rr = 0; rr <= Math.min( c + 1, N - 1 ); rr++ ) {
			H[ rr + ( c * N ) ] = r();
		}
	}
	return H;
}

async function run() {
	var dhseqr = await load( 'lapack', 'dhseqr' );
	var dtrexc = await load( 'lapack', 'dtrexc' );
	var dlansf = await load( 'lapack', 'dlansf' );
	var zlansf = await load( 'lapack', 'zlansf' );
	var zlanhf = await load( 'lapack', 'zlanhf' );
	var dsapps = await load( 'arpack', 'dsapps' );
	var zhseqr = await load( 'lapack', 'zhseqr' );
	var dsbgst = await load( 'lapack', 'dsbgst' );
	var zhbgst = await load( 'lapack', 'zhbgst' );
	var Complex128Array = ( await import( '@stdlib/array/complex128/lib/index.js' ) ).default;
	var cases = [];
	var out = [];
	var c;

	// dhseqr: Schur form of a random upper Hessenberg matrix. N > 75 runs
	// dlaqr0, whose deflation windows run dlaqr3 -> dlaqr4 -> dlaqr2 ->
	// dtrexc -> dlaexc, and whose sweeps run dlaqr5.
	[ 100, 200, 400 ].forEach( function each( N ) {
		cases.push({
			'name': 'dhseqr schur N=' + N,
			'budget': 1500,
			'setup': function setup() {
				var H0 = hessenberg( N, N );
				var H = new Float64Array( H0.length );
				var Z = new Float64Array( N * N );
				var WR = new Float64Array( N );
				var WI = new Float64Array( N );
				var work = new Float64Array( N * N );
				return {
					'fn': function fn() {
						H.set( H0 );
						dhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, Z, 1, N, 0, work, 1, 0 );
					},
					'outputs': [ H, Z, WR, WI ]
				};
			}
		});
	});

	// dtrexc: move the last diagonal block of a real Schur form to the top,
	// updating Q: N - 1 adjacent swaps through dlaexc.
	[ 100, 300 ].forEach( function each( N ) {
		cases.push({
			'name': 'dtrexc last->first N=' + N,
			'budget': 1500,
			'setup': function setup() {
				var T0 = hessenberg( N, 7 * N );
				var Q0 = new Float64Array( N * N );
				var T = new Float64Array( N * N );
				var Q = new Float64Array( N * N );
				var WR = new Float64Array( N );
				var WI = new Float64Array( N );
				var work = new Float64Array( N * N );
				var ifst = new Int32Array( 1 );
				var ilst = new Int32Array( 1 );
				dhseqr( 'schur', 'initialize', N, 0, N - 1, T0, 1, N, 0, WR, 1, 0, WI, 1, 0, Q0, 1, N, 0, work, 1, 0 );
				return {
					'fn': function fn() {
						T.set( T0 );
						Q.set( Q0 );
						ifst[ 0 ] = N - 1;
						ilst[ 0 ] = 0;
						dtrexc( 'update', N, T, 1, N, 0, Q, 1, N, 0, ifst, ilst, work, 1, 0 );
					},
					'outputs': [ T, Q ]
				};
			}
		});
	});

	// dlansf / zlansf / zlanhf: every norm, transr and uplo on an RFP matrix.
	[ [ 'dlansf', 1000 ], [ 'zlansf', 500 ], [ 'zlanhf', 500 ] ].forEach( function each( p ) {
		var N = p[ 1 ];
		cases.push({
			'name': p[ 0 ] + ' all 16 variants N=' + N,
			'budget': 1500,
			'setup': function setup() {
				var len = ( N * ( N + 1 ) ) / 2;
				var r = rng( N );
				var work = new Float64Array( N );
				var res = new Float64Array( 16 );
				var A;
				var v;
				var j;
				var fnc;
				var trans;
				if ( p[ 0 ] === 'dlansf' ) {
					A = new Float64Array( len );
					v = A;
					fnc = dlansf;
					trans = 'transpose';
				} else {
					A = new Complex128Array( len );
					v = new Float64Array( A.buffer );
					fnc = ( p[ 0 ] === 'zlansf' ) ? zlansf : zlanhf;
					trans = 'conjugate-transpose';
				}
				for ( j = 0; j < v.length; j++ ) {
					v[ j ] = r();
				}
				return {
					'fn': function fn() {
						var k = 0;
						var nm;
						var t;
						var u;
						for ( nm of [ 'max', 'one-norm', 'inf-norm', 'frobenius' ] ) {
							for ( t of [ 'no-transpose', trans ] ) {
								for ( u of [ 'upper', 'lower' ] ) {
									res[ k ] = fnc( nm, t, u, N, A, 1, 0, work, 1, 0 );
									k += 1;
								}
							}
						}
					},
					'outputs': [ res ]
				};
			}
		});
	});

	// dsapps: apply np implicit shifts to a length-n Lanczos factorization.
	[ [ 2000, 20, 20 ], [ 10000, 40, 40 ] ].forEach( function each( p ) {
		var n = p[ 0 ];
		var kev = p[ 1 ];
		var np = p[ 2 ];
		cases.push({
			'name': 'dsapps n=' + n + ' kev=' + kev + ' np=' + np,
			'budget': 1500,
			'setup': function setup() {
				var m = kev + np;
				var r = rng( n + m );
				var V0 = new Float64Array( n * m );
				var H0 = new Float64Array( m * 2 );
				var R0 = new Float64Array( n );
				var shift = new Float64Array( np );
				var V = new Float64Array( V0.length );
				var H = new Float64Array( H0.length );
				var R = new Float64Array( n );
				var Q = new Float64Array( m * m );
				var workd = new Float64Array( 2 * n );
				var j;
				for ( j = 0; j < V0.length; j++ ) {
					V0[ j ] = r();
				}
				for ( j = 0; j < n; j++ ) {
					R0[ j ] = r();
				}
				for ( j = 0; j < m; j++ ) {
					H0[ j ] = ( j === 0 ) ? 0.0 : 0.5 + ( 0.25 * r() );
					H0[ m + j ] = 4.0 * r();
				}
				for ( j = 0; j < np; j++ ) {
					shift[ j ] = 4.0 * r();
				}
				return {
					'fn': function fn() {
						V.set( V0 );
						H.set( H0 );
						R.set( R0 );
						dsapps( n, kev, np, shift, 1, 0, V, 1, n, 0, H, 1, m, 0, R, 1, 0, Q, 1, m, 0, workd, 1, 0 );
					},
					'outputs': [ V, H, R, Q ]
				};
			}
		});
	});

	// zhseqr: complex Schur form; sweeps run zlaqr5.
	[ 100, 200 ].forEach( function each( N ) {
		cases.push({
			'name': 'zhseqr schur N=' + N,
			'budget': 1500,
			'setup': function setup() {
				var H0 = new Complex128Array( N * N );
				var h0 = new Float64Array( H0.buffer );
				var Hb = new Float64Array( hessenberg( N, N ).buffer );
				var im = hessenberg( N, N + 1 );
				var H = new Complex128Array( N * N );
				var Z = new Complex128Array( N * N );
				var w = new Complex128Array( N );
				var work = new Complex128Array( N * N );
				var j;
				for ( j = 0; j < N * N; j++ ) {
					h0[ 2 * j ] = Hb[ j ];
					h0[ ( 2 * j ) + 1 ] = im[ j ];
				}
				return {
					'fn': function fn() {
						H.set( H0 );
						zhseqr( 'schur', 'initialize', N, 0, N - 1, H, 1, N, 0, w, 1, 0, Z, 1, N, 0, work, 1, 0 );
					},
					'outputs': [ new Float64Array( H.buffer ), new Float64Array( Z.buffer ), new Float64Array( w.buffer ) ]
				};
			}
		});
	});

	// dsbgst / zhbgst: reduce a banded definite pencil to standard form
	// (vect = 'update', so X is formed too).
	[ [ 'dsbgst', 300, 12, 6 ], [ 'zhbgst', 300, 12, 6 ] ].forEach( function each( p ) {
		var cx = ( p[ 0 ] === 'zhbgst' );
		var N = p[ 1 ];
		var ka = p[ 2 ];
		var kb = p[ 3 ];
		cases.push({
			'name': p[ 0 ] + ' N=' + N + ' ka=' + ka + ' kb=' + kb,
			'budget': 1500,
			'setup': function setup() {
				var r = rng( N + ka );
				var w = cx ? 2 : 1;
				var A0 = new Float64Array( w * ( ka + 1 ) * N );
				var B0 = new Float64Array( w * ( kb + 1 ) * N );
				var A = new Float64Array( A0.length );
				var B = new Float64Array( B0.length );
				var X = new Float64Array( w * N * N );
				var work = new Float64Array( 2 * N * w );
				var rwork = new Float64Array( N );
				var j;
				var i;
				// Upper band storage: diagonal in row ka (kb); real diagonals.
				for ( j = 0; j < N; j++ ) {
					for ( i = 0; i <= ka; i++ ) {
						A0[ w * ( i + ( j * ( ka + 1 ) ) ) ] = ( i === ka ) ? 4.0 + r() : r() - 0.5;
						if ( cx && i !== ka ) {
							A0[ ( w * ( i + ( j * ( ka + 1 ) ) ) ) + 1 ] = r() - 0.5;
						}
					}
					for ( i = 0; i <= kb; i++ ) {
						B0[ w * ( i + ( j * ( kb + 1 ) ) ) ] = ( i === kb ) ? 2.0 + r() : 0.1 * ( r() - 0.5 );
						if ( cx && i !== kb ) {
							B0[ ( w * ( i + ( j * ( kb + 1 ) ) ) ) + 1 ] = 0.1 * ( r() - 0.5 );
						}
					}
				}
				return {
					'fn': function fn() {
						A.set( A0 );
						B.set( B0 );
						if ( cx ) {
							zhbgst( 'update', 'upper', N, ka, kb, new Complex128Array( A.buffer ), 1, ka + 1, 0, new Complex128Array( B.buffer ), 1, kb + 1, 0, new Complex128Array( X.buffer ), 1, N, 0, new Complex128Array( work.buffer ), 1, 0, rwork, 1, 0 );
						} else {
							dsbgst( 'update', 'upper', N, ka, kb, A, 1, ka + 1, 0, B, 1, kb + 1, 0, X, 1, N, 0, work, 1, 0 );
						}
					},
					'outputs': [ A, B, X ]
				};
			}
		});
	});

	for ( c of cases ) {
		if ( ONLY && c.name.indexOf( ONLY ) < 0 ) {
			continue;
		}
		var s = c.setup();
		var ms = time( s.fn, c.budget );
		s.fn();
		out.push({
			'name': c.name,
			'ms': ms,
			'hash': hashOf( s.outputs )
		});
		if ( !JSON_OUT ) {
			console.log( c.name.padEnd( 34 ) + ms.toFixed( 3 ).padStart( 10 ) + ' ms   ' + out[ out.length - 1 ].hash );
		}
	}
	if ( JSON_OUT ) {
		console.log( JSON.stringify( out ) );
	}
}
