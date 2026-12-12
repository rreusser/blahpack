/**
* Layout probe (CONVENTIONS S13, D5a; ticket 0005): checks at run time that a
* routine honors every stride and offset it declares, including the
* workspace's, so a caller who passes a nonzero offset or a non-unit stride
* gets the result the routine gives at offset 0 and unit stride.
*
* 1.  Record: the module's own tests run with test/harness/replay-record.mjs
*     preloaded (as for bin/wrapper-replay.mjs), giving valid `strided.js`
*     calls. Tests almost always use offset 0 and the natural strides, so
*     these are the reference results.
* 2.  Relocate: each array argument with an offset is copied into larger
*     storage at element `P + m*i` (old element `i`), with poison in every
*     other slot: before it, after it (a workspace: before only, since a
*     routine may size its blocking from the workspace it gets, CONVENTIONS
*     W6) and, with `m = 2`, between its elements. Its strides are
*     multiplied by `m` and its offset becomes `P + m*offset`, so the call
*     addresses the same elements.
*     -   `offset`: `m = 1` for every array (every offset moves).
*     -   `stride x2`: `m = 2` for every matrix, vector and packed array;
*         workspaces as in `offset`.
*     -   `reversed`: every matrix, vector and packed array stored back to
*         front (old element `i` at `P + len - 1 - i`), every stride negated,
*         the offset moved to the same element: the call addresses the same
*         elements through negative strides. Workspaces as in `offset`.
*     -   `workspace stride x2`: `m = 2` for the workspaces only. A strided
*         wrapper that accepts only unit workspace stride rejects it, which
*         is skipped.
* 3.  Run each variant three times, with the poison NaN, 0 and 0.375
*     (integers 0, 1, 2). A finding is a run that reads the poison (the three
*     differ), writes it, or whose results, mapped back to the original
*     layout, differ from the recorded call's: bit for bit for `offset`;
*     for the other variants, beyond rounding (a reference BLAS kernel may
*     sum in another order at unit stride, CONVENTIONS X8).
*
* Calls `strided.js` rejects in the original layout, or that time out, are
* skipped. Modules whose base.js keeps Fortran SAVE state (dlacon, zlacon)
* are not probed: a relocated rerun does not start from the same state.
*/

import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { record, layout, kindOf, decode, flat, isComplexArray, isArrayArg, retEqual, paramNames, bounded, classifyDiff, CallTimeout } from './replay.js';

const require = createRequire( import.meta.url );
const specLib = require( '../../lint/lib/spec.cjs' );

// Recorded calls probed per module, spread over the whole set.
const MAX_CALLS = Number( process.env.LAYOUT_PROBE_CALLS ) || 16;

// A module's probing stops after this many ms (the calls are skipped).
const MODULE_MS = 60000;

// Per-run cap for a relocated call, as a multiple of the original call's time.
const SLOW_FACTOR = 20;
const MIN_MS = 1000;

// Poison slots before (and after) each relocated array.
const P = 7;

const FILL = [ { 'float': NaN, 'int': 0 }, { 'float': 0.0, 'int': 1 }, { 'float': 0.375, 'int': 2 } ];

const VARIANTS = [
	{ 'name': 'offset', 'm': () => 1 },
	{ 'name': 'stride x2', 'm': ( kind ) => ( ( kind === 'workspace' || kind === 'offsetScalar' ) ? 1 : 2 ) },
	{ 'name': 'reversed', 'm': ( kind ) => ( ( kind === 'workspace' || kind === 'offsetScalar' ) ? 1 : -1 ) },
	{ 'name': 'workspace stride x2', 'm': ( kind ) => ( ( kind === 'workspace' ) ? 2 : 1 ), 'needs': 'workspace' }
];

// --- relocation ------------------------------------------------------------

/**
* Position of old element `i` in relocated storage: `P + m*i` for `m > 0`;
* for `m = -1`, the array reversed (`P + len - 1 - i`), so every stride
* changes sign and the call addresses the same elements.
*
* @private
* @param {integer} m - multiplier (1, 2 or -1)
* @param {NonNegativeInteger} len - array length
* @returns {Function} `( i ) => position`
*/
function posOf( m, len ) {
	return ( m < 0 ) ? ( i ) => P + ( len - 1 ) - i : ( i ) => P + ( m * i );
}

function isIntArray( x ) {
	return x instanceof Int32Array || x instanceof Int16Array || x instanceof Int8Array || x instanceof Uint8Array || x instanceof Uint16Array || x instanceof Uint32Array;
}

function isStorage( x ) {
	return Boolean( x ) && ( isComplexArray( x ) || ( ArrayBuffer.isView( x ) && !( x instanceof DataView ) ) );
}

/**
* Relocates every array argument of a decoded call that has an offset:
* element `i` moves to `P + m*i`, strides are multiplied by `m`, the offset
* becomes `P + m*offset`.
*
* @private
* @param {Array} args - decoded strided arguments (modified in place)
* @param {Array<Object>} groups - spec argument groups
* @param {Function} mOf - `( kind ) => m`
* @param {Object} fill - `{ float, int }` poison values
* @returns {Array<Object>} `{ at, m, pad, fill }` for each relocated array
*/
function relocate( args, groups, mOf, fill ) {
	const out = [];
	for ( const g of groups ) {
		// A 2-D workspace (dlarfb_gett's WORK, LDWORK) is a workspace too:
		// strided.js checks its length forward from its offset (W6).
		const kind = ( kindOf( g ) === 'matrix' && g.param.role === 'workspace' ) ? 'workspace' : kindOf( g );
		const x = args[ g.at ];
		if ( kind === 'plain' || !g.names.length || !isStorage( x ) ) {
			continue;
		}
		const m = mOf( kind );
		const len = x.length;
		const k = isComplexArray( x ) ? 2 : 1;
		const n = P + ( Math.abs( m ) * len ) + ( ( kind === 'workspace' ) ? 0 : P );
		const at = posOf( m, len );
		const y = new x.constructor( n );
		const fy = flat( y );
		const fx = flat( x );
		const f = isIntArray( x ) ? fill.int : fill.float;
		const pad = new Uint8Array( n ).fill( 1 );
		fy.fill( f );
		for ( let i = 0; i < len; i++ ) {
			const j = at( i );
			pad[ j ] = 0;
			for ( let c = 0; c < k; c++ ) {
				fy[ ( j * k ) + c ] = fx[ ( i * k ) + c ];
			}
		}
		args[ g.at ] = y;
		// Strides: every name between the array and its offset.
		for ( let s = 1; s < g.names.length - 1; s++ ) {
			args[ g.at + s ] *= m;
		}
		const oi = g.at + g.names.length - 1;
		args[ oi ] = at( args[ oi ] );
		out.push( { 'at': g.at, 'm': m, 'pos': at, 'pad': pad, 'fill': f } );
	}
	return out;
}

/**
* Maps the relocated arrays of a run back to the original layout.
*
* @private
* @param {Array} args - relocated arguments after the call
* @param {Array<Object>} pads - from `relocate`
* @param {Array} like - original arguments (for lengths)
* @returns {Array} arguments in the original layout
*/
function mapBack( args, pads, like ) {
	const out = args.slice();
	for ( const p of pads ) {
		const x = like[ p.at ];
		const y = new x.constructor( x.length );
		const fy = flat( y );
		const fx = flat( args[ p.at ] );
		const k = isComplexArray( x ) ? 2 : 1;
		for ( let i = 0; i < x.length; i++ ) {
			for ( let c = 0; c < k; c++ ) {
				fy[ ( i * k ) + c ] = fx[ ( p.pos( i ) * k ) + c ];
			}
		}
		out[ p.at ] = y;
	}
	return out;
}

// First poison slot a run wrote, or null.
function padWrite( args, pads, names ) {
	for ( const p of pads ) {
		const f = flat( args[ p.at ] );
		const k = isComplexArray( args[ p.at ] ) ? 2 : 1;
		for ( let j = 0; j < p.pad.length; j++ ) {
			if ( !p.pad[ j ] ) {
				continue;
			}
			for ( let c = 0; c < k; c++ ) {
				if ( !Object.is( f[ ( j * k ) + c ], p.fill ) ) {
					return names[ p.at ] + ' (poison slot ' + j + ' of ' + p.pad.length + ')';
				}
			}
		}
	}
	return null;
}

// Typed-array outputs of a call, flattened, for classifyDiff; null for others.
function outputs( args, ret ) {
	const out = args.map( ( x ) => ( ( isArrayArg( x ) && !Array.isArray( x ) ) ? Array.from( flat( x ) ) : null ) );
	if ( typeof ret === 'number' ) {
		out.push( [ ret ] );
	} else if ( ret !== void 0 && !args.includes( ret ) ) {
		out.push( null );
	}
	return out;
}

// First bit-level difference between two outputs lists, or null.
function firstDiff( exp, act, names ) {
	for ( let i = 0; i < exp.length; i++ ) {
		if ( exp[ i ] === null || act[ i ] === null ) {
			continue;
		}
		const k = ( i < names.length ) ? names[ i ] : 'return value';
		for ( let j = 0; j < exp[ i ].length; j++ ) {
			if ( !Object.is( exp[ i ][ j ], act[ i ][ j ] ) ) {
				return k + ' (flat ' + j + ') ' + act[ i ][ j ] + ', expected ' + exp[ i ][ j ];
			}
		}
	}
	return null;
}

function errText( e ) {
	return ( e instanceof CallTimeout ) ? 'did not return' : ( e.name + ': ' + String( e.message ).slice( 0, 160 ) );
}

// --- module ----------------------------------------------------------------

function sample( recs ) {
	if ( recs.length <= MAX_CALLS ) {
		return recs;
	}
	const out = [];
	for ( let i = 0; i < MAX_CALLS; i++ ) {
		out.push( recs[ Math.floor( i * recs.length / MAX_CALLS ) ] );
	}
	return out;
}

function describeShort( rec, names ) {
	return rec.map( ( e, i ) => ( ( 'v' in e && ( typeof e.v === 'number' || typeof e.v === 'string' ) ) ? names[ i ] + '=' + JSON.stringify( e.v ) : null ) ).filter( Boolean ).join( ' ' );
}

/**
* Probes one module.
*
* @param {string} dir - module directory (lib/<pkg>/<routine>)
* @param {Object} [options] - `{ recs }`: recorded calls (harness self-tests)
* @returns {Promise<Object>} report
*/
async function probeLayout( dir, options ) {
	const opts = Object.assign( { 'recs': null }, options );
	const routine = path.basename( dir );
	const report = { 'routine': routine, 'recorded': 0, 'calls': 0, 'variants': 0, 'rounding': 0, 'findings': [], 'skipped': {} };
	const skip = ( why ) => {
		report.skipped[ why ] = ( report.skipped[ why ] || 0 ) + 1;
	};
	const spec = specLib.load( routine );
	if ( !spec || !Array.isArray( spec.params ) ) {
		report.error = 'no spec';
		return report;
	}
	const file = path.join( dir, 'lib', 'strided.js' );
	if ( !fs.existsSync( file ) ) {
		report.error = 'no strided.js';
		return report;
	}
	const baseNs = await import( pathToFileURL( path.join( dir, 'lib', 'base.js' ) ).href );
	if ( baseNs.SAVE ) {
		report.saveState = true;
		return report;
	}
	const nd = ( await import( pathToFileURL( file ).href ) ).default;
	const groups = layout( spec );
	const names = specLib.base( spec );
	const have = paramNames( nd );
	if ( have.join( ',' ).toLowerCase() !== names.join( ',' ).toLowerCase() ) {
		report.error = 'strided.js parameters (' + have.join( ', ' ) + ') differ from the spec projection (' + names.join( ', ' ) + ')';
		return report;
	}
	const relocatable = groups.filter( ( g ) => kindOf( g ) !== 'plain' && g.names.length > 1 );
	if ( !relocatable.length ) {
		return report;
	}
	report.probed = true;
	const hasWork = relocatable.some( ( g ) => g.param.role === 'workspace' );
	const intArgs = new Set();
	const recs = opts.recs || record( dir, routine );
	report.recorded = recs.length;
	const started = Date.now();
	const seen = new Set();
	const find = ( variant, detail, rec ) => {
		const key = variant + '\u0000' + detail.replace( /-?\d+(\.\d+)?(e[-+]?\d+)?/g, '#' );
		if ( seen.has( key ) || report.findings.length >= 20 ) {
			return;
		}
		seen.add( key );
		report.findings.push( { 'variant': variant, 'detail': detail, 'call': describeShort( rec, names ) } );
	};
	for ( const rec of sample( recs ) ) {
		if ( rec.length !== names.length ) {
			skip( 'argument count differs from the spec' );
			continue;
		}
		if ( Date.now() - started > MODULE_MS ) {
			skip( 'module time budget spent' );
			continue;
		}
		const args0 = rec.map( decode );
		args0.forEach( ( x, i ) => {
			if ( isIntArray( x ) ) {
				intArgs.add( i );
			}
		});
		let ret0;
		const t0 = Date.now();
		try {
			ret0 = bounded( nd, args0, 60000 );
		} catch ( e ) {
			skip( 'recorded call: ' + ( ( e instanceof CallTimeout ) ? 'timed out' : 'threw' ) );
			continue;
		}
		const ms = Math.max( MIN_MS, SLOW_FACTOR * ( Date.now() - t0 ) );
		const exp = outputs( args0, ret0 );
		report.calls += 1;
		for ( const v of VARIANTS ) {
			if ( v.needs === 'workspace' && !hasWork ) {
				continue;
			}
			const runs = FILL.map( ( fill ) => {
				const args = rec.map( decode );
				const pads = relocate( args, groups, v.m, fill );
				let ret;
				let err = null;
				try {
					ret = bounded( nd, args, ms );
				} catch ( e ) {
					err = e;
				}
				return { 'args': args, 'pads': pads, 'ret': ret, 'err': err };
			});
			const a = runs[ 0 ];
			if ( runs.every( ( r ) => r.err instanceof CallTimeout ) ) {
				skip( v.name + ': timed out' );
				continue;
			}
			if ( a.err && runs.every( ( r ) => r.err && errText( r.err ) === errText( a.err ) ) ) {
				// strided.js validates strides it cannot take (workspace
				// stride 1 only): a rejection, not a finding.
				if ( a.err instanceof RangeError && v.name !== 'offset' && /stride/i.test( a.err.message ) ) {
					skip( v.name + ': rejected by strided.js' );
					continue;
				}
				find( v.name, 'threw ' + errText( a.err ) + ' (the original layout returned)', rec );
				continue;
			}
			report.variants += 1;
			let bad = null;
			// Reads the poison: the three runs differ.
			for ( let r = 1; r < runs.length && !bad; r++ ) {
				const b = runs[ r ];
				if ( a.err || b.err ) {
					bad = 'reads outside its storage: with NaN poison ' + ( a.err ? errText( a.err ) : 'returned' ) + ', with poison ' + FILL[ r ].float + ' ' + ( b.err ? errText( b.err ) : 'returned' );
					break;
				}
				const d = firstDiff( outputs( mapBack( a.args, a.pads, args0 ), a.ret ), outputs( mapBack( b.args, b.pads, args0 ), b.ret ), names );
				if ( d ) {
					bad = 'reads outside its storage: ' + d + ' with poison ' + FILL[ r ].float + ' (NaN poison differs)';
				}
			}
			for ( const r of runs ) {
				if ( bad ) {
					break;
				}
				const w = padWrite( r.args, r.pads, names );
				if ( w ) {
					bad = 'writes outside its storage: ' + w;
				}
			}
			if ( !bad ) {
				// Use the run whose poison is 0.375: a NaN poison read would
				// already have been caught above.
				const act = outputs( mapBack( runs[ 2 ].args, runs[ 2 ].pads, args0 ), runs[ 2 ].ret );
				const cls = classifyDiff( exp, act, intArgs, false );
				if ( cls === 'rounding' && v.name !== 'offset' ) {
					report.rounding += 1;
				} else if ( cls !== 'same' ) {
					bad = 'differs from the original layout: ' + ( firstDiff( exp, act, names ) || cls ) + ' [' + cls + ']';
				} else if ( !retEqual( ret0, runs[ 2 ].ret ) && !args0.includes( ret0 ) && typeof ret0 !== 'number' && ret0 !== void 0 && typeof ret0 !== 'object' ) {
					bad = 'return value ' + JSON.stringify( runs[ 2 ].ret ) + ', expected ' + JSON.stringify( ret0 );
				}
			}
			if ( bad ) {
				find( v.name, bad, rec );
			}
		}
	}
	return report;
}

export { probeLayout, relocate, mapBack };
