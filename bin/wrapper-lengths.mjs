#!/usr/bin/env node

/**
* Wrapper vector-length check (ticket 0068).
*
* A `<routine>.js` wrapper turns each vector stride into a starting offset
* with `stride2offset( n, stride )`, so `n` must be the vector's length. A
* wrong `n` is invisible with positive strides (the offset is then 0) and
* moves every access with negative ones: `dorg2r` with TAU of length N
* instead of K returned NaN. The wrapper replay (bin/wrapper-replay.mjs)
* checks the lengths the recorded test calls touch; this checks every
* `stride2offset` call against the dimension the reference documents.
*
* For each wrapper call `stride2offset( n, strideX )`, the `\param` block of
* X in the reference source gives `dimension (expr)`:
*   - unconditional: `n` and `expr` (with `*abs(INCX)` dropped, so
*     `1+(N-1)*abs(INCX)` is N) are evaluated at three sample assignments
*     of their variables, matched by name without case, and must agree;
*   - conditional (`(M-1) if SIDE = 'L' (N-1) if SIDE = 'R'`, `... when
*     TRANS = 'N' ... otherwise`): `n` must depend on an option (a `?:`) or
*     be a variable the wrapper computes.
* A difference that is right (the reference's documented dimension is not
* what it touches, or the variables are related in a way the sampling does
* not know) is recorded with its reason in test/wrapper-lengths.reviewed.json,
* keyed `<routine> <PARAM>` and holding the wrapper's `n` it was reviewed
* for, so it goes stale when the line changes.
*
* Usage:
*   node bin/wrapper-lengths.mjs [--check] [--verbose]
*
* `--check` exits 1 on an unreviewed difference or a stale reviewed entry.
*/

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const REVIEWED = path.join( ROOT, 'test', 'wrapper-lengths.reviewed.json' );
const REF = path.join( ROOT, 'data', 'lapack-3.12.1' );
const SAMPLES = [ 7, 5, 3, 2, 4, 11, 13, 17 ];
const CALL = /stride2offset\(\s*((?:[^()]|\((?:[^()]|\([^()]*\))*\))*?),\s*stride(\w+)\s*\)/g;
const DIM = /dimension\s*(?:at least\s*)?(\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\))/i;
const PAREN = /\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)/.source;
// A condition on an option's quoted value (`if SIDE = 'L'`, not `If INFO = 0`)
// followed by an alternative.
const CONDITIONAL = new RegExp( '^[,;]?\\s*(?:if|when)\\s+\\w+\\s*=\\s*\'[^.]*?(?:\\bor\\b|\\botherwise\\b|' + PAREN + '\\s*(?:if|when)\\b)', 'i' );

function referenceSource( r ) {
	const dirs = [ path.join( REF, 'SRC' ), path.join( REF, 'BLAS', 'SRC' ) ];
	for ( const d of dirs ) {
		for ( const ext of [ '.f', '.f90' ] ) {
			const f = path.join( d, r + ext );
			if ( fs.existsSync( f ) ) {
				return fs.readFileSync( f, 'utf8' );
			}
		}
	}
	return null;
}

// The `\param` text of X, comment markers stripped, on one line.
function paramDoc( src, name ) {
	const m = new RegExp( '\\\\param\\[[^\\]]*\\]\\s+' + name + '\\b([\\s\\S]*?)(?=\\\\param|\\n\\*\\s*Authors|\\n\\*\\s*=====)', 'i' ).exec( src );
	if ( !m ) {
		return null;
	}
	return m[ 1 ].split( '\n' ).map( ( l ) => l.replace( /^\*>\s?/, '' ) ).join( ' ' ).replace( /\s+/g, ' ' );
}

function toJs( expr ) {
	return expr.replace( /\*\s*abs\(\s*INC\w*\s*\)/ig, '' ).replace( /\*\s*INC\w+/ig, '' ).replace( /\[\s*0\s*\]/g, '' ).replace( /\bMath\.(min|max)\(/g, '$1(' ).replace( /\b(min|max)\(/ig, ( s, f ) => 'Math.' + f.toLowerCase() + '(' );
}

function evaluate( expr, sample ) {
	const ids = [ ...new Set( ( expr.match( /[A-Za-z_]\w*/g ) || [] ).filter( ( x ) => x !== 'Math' && x !== 'min' && x !== 'max' ) ) ];
	const vals = ids.map( ( id ) => sample( id.toUpperCase() ) );
	return Function( ...ids, '"use strict"; return (' + expr + ');' )( ...vals ); // eslint-disable-line no-new-func
}

function audit() {
	const out = [];
	for ( const pkg of [ 'blas', 'lapack' ] ) {
		for ( const r of fs.readdirSync( path.join( ROOT, 'lib', pkg ) ).sort() ) {
			const w = path.join( ROOT, 'lib', pkg, r, 'lib', r + '.js' );
			const ref = fs.existsSync( w ) && referenceSource( r );
			if ( !ref ) {
				continue;
			}
			const src = fs.readFileSync( w, 'utf8' );
			// A scalar index the JS takes 0-based (S12) is one less than the
			// reference's value: evaluate the wrapper's `n` with that value.
			const sp = path.join( ROOT, 'spec', r + '.json' );
			const zero = new Set( fs.existsSync( sp ) ? ( JSON.parse( fs.readFileSync( sp, 'utf8' ) ).params || [] ).filter( ( p ) => p.index === true && p.base === 0 && !p.dims ).map( ( p ) => p.fortran ) : [] );
			let m;
			CALL.lastIndex = 0;
			while ( ( m = CALL.exec( src ) ) ) {
				const n = m[ 1 ].trim().replace( /\s+/g, ' ' );
				const param = m[ 2 ];
				const doc = paramDoc( ref, param );
				const dm = doc && DIM.exec( doc );
				if ( !dm ) {
					continue;
				}
				const dim = dm[ 1 ];
				const after = doc.slice( dm.index + dm[ 0 ].length );
				const item = { 'key': r + ' ' + param, 'routine': r, 'param': param, 'n': n, 'dimension': dim };
				if ( CONDITIONAL.test( after ) ) {
					// `?:` on an option, or a variable the wrapper computes (ddisna's K).
					if ( !/\?/.test( n ) && !( /^\w+$/.test( n ) && new RegExp( '\\b(?:const|let)\\s+' + n + '\\s*=|^\\s*' + n + '\\s*=', 'm' ).test( src ) ) ) {
						out.push( Object.assign( item, { 'problem': 'the reference dimension depends on an option (' + dim + after.slice( 0, 60 ) + '...) but the wrapper length does not' } ) );
					}
					continue;
				}
				if ( /\?/.test( n ) ) {
					continue;
				}
				let differs = null;
				for ( let s = 0; s < 3; s++ ) {
					const values = new Map();
					let next = s;
					const sample = ( id ) => {
						if ( !values.has( id ) ) {
							values.set( id, SAMPLES[ next++ % SAMPLES.length ] );
						}
						return values.get( id );
					};
					let a;
					let b;
					try {
						a = evaluate( toJs( dim ), sample );
						b = evaluate( toJs( n ), ( id ) => sample( id ) - ( zero.has( id ) ? 1 : 0 ) );
					} catch ( e ) {
						break;
					}
					if ( a !== b ) {
						differs = 'reference ' + a + ', wrapper ' + b + ' at ' + [ ...values ].map( ( [ k, v ] ) => k + ' = ' + v ).join( ', ' );
						break;
					}
				}
				if ( differs ) {
					out.push( Object.assign( item, { 'problem': 'the wrapper length differs from the reference dimension ' + dim + ' (' + differs + ')' } ) );
				}
			}
		}
	}
	return out;
}

function main( argv ) {
	const reviewed = JSON.parse( fs.readFileSync( REVIEWED, 'utf8' ) );
	const found = audit();
	const keys = new Set( found.map( ( f ) => f.key ) );
	let bad = 0;
	for ( const f of found ) {
		const r = reviewed[ f.key ];
		if ( r && r.n === f.n ) {
			if ( argv.includes( '--verbose' ) ) {
				console.log( 'reviewed  ' + f.key + ': ' + r.why );
			}
			continue;
		}
		bad += 1;
		console.log( ( r ? 'STALE     ' : 'DIFFERS   ' ) + f.key + ': `' + f.n + '` -- ' + f.problem );
	}
	for ( const k of Object.keys( reviewed ) ) {
		if ( k[ 0 ] !== '_' && !keys.has( k ) ) {
			bad += 1;
			console.log( 'unused reviewed entry (the wrapper now agrees with the reference, or the line is gone): ' + k );
		}
	}
	console.log( found.length + ' wrapper lengths differ from the reference dimension, ' + ( found.length - found.filter( ( f ) => !( reviewed[ f.key ] && reviewed[ f.key ].n === f.n ) ).length ) + ' reviewed; ' + bad + ' unexplained' );
	if ( argv.includes( '--check' ) && bad ) {
		process.exitCode = 1;
	}
}

main( process.argv.slice( 2 ) );
