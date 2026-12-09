// Every early return in a module's base.js that tests a size the reference
// never returns on is reviewed against the reference (ticket 0099; CONVENTIONS
// V10). Such a return is often harmless (the reference only runs empty loops
// at that size), but it can skip work the reference still does: dgesvx
// returned on `nrhs === 0` where the reference still factors A and computes
// RCOND; dgeqp3 returned on `M === 0` where the reference still sets JPVT.
//
// A candidate is an `if ( <cond> ) { ... return ...; }` at the top level of a
// function in lib/blas/<r>/lib/base.js or lib/lapack/<r>/lib/base.js whose
// condition tests a name against 0 or 1 (`N === 0`, `nrhs <= 0`, `M < 1`) that
// no quick return of the reference tests the same way. The reference's quick
// returns are the IF statements of <r>.f (or .f90) whose THEN block RETURNs,
// or which guard the rest of the routine with an ELSE. Bodies that throw or
// return a negative INFO (argument errors) and stride/offset fast paths are
// not candidates.
//
// test/quick-returns.reviewed.json records, per routine and condition, a
// verdict sentence:
//   "ok: <why the reference writes nothing the JS skips>"
//   "undefined: <why the reference's behavior at that size is not defined>"
//   "helper: <the helper function the return is in>"
// A divergence is fixed in base.js (and then is no longer a candidate), never
// recorded.
//
// Usage: node bin/quick-returns.mjs [--check] [--list] [routine ...]
//   --check   exit 1 if a candidate has no verdict or a verdict has no candidate
//   --list    print every candidate (default: only those with no verdict)
//   routine   limit to these routines (default: all)

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const REF = JSON.parse( fs.readFileSync( path.join( ROOT, 'data', 'reference.json' ), 'utf8' ) );
const LAPACK = path.join( ROOT, 'data', 'lapack-' + REF.lapack );
const REVIEWED = path.join( ROOT, 'test', 'quick-returns.reviewed.json' );
const VERDICT = /^(ok|undefined|helper): \S/;

/**
* Splits fixed- or free-form Fortran into upper-cased statements, joining
* continuation lines and dropping comments.
*
* @param {string} src - Fortran source
* @param {boolean} free - whether the source is free-form (.f90)
* @returns {Array<string>} statements
*/
function statements( src, free ) {
	const out = [];
	let pending = '';
	for ( const raw of src.split( '\n' ) ) {
		if ( free ) {
			const line = raw.replace( /!.*$/, '' ).trim();
			if ( !line ) {
				continue;
			}
			if ( line.endsWith( '&' ) ) {
				pending += line.slice( 0, -1 ) + ' ';
				continue;
			}
			out.push( ( pending + line ).toUpperCase() );
			pending = '';
			continue;
		}
		if ( /^[*cC!]/.test( raw ) ) {
			continue;
		}
		if ( /^ {5}[^ 0]/.test( raw ) && out.length ) {
			out[ out.length - 1 ] += ' ' + raw.slice( 6 ).trim().toUpperCase();
		} else if ( raw.trim() ) {
			out.push( raw.trim().toUpperCase() );
		}
	}
	return out;
}

/**
* Returns the names the reference's quick returns test against zero (`N`), or
* against one (`N<=1`).
*
* @param {Array<string>} S - statements
* @returns {Set<string>} tested names
*/
function referenceTests( S ) {
	const names = new Set();
	const isIfThen = ( s ) => /^(?:ELSE\s*)?IF\s*\(.*\)\s*THEN$/.test( s );
	for ( let i = 0; i < S.length; i++ ) {
		let cond = null;
		let m = S[ i ].match( /^IF\s*\((.*)\)\s*RETURN$/ );
		if ( m ) {
			cond = m[ 1 ];
		} else if ( ( m = S[ i ].match( /^(?:ELSE\s*)?IF\s*\((.*)\)\s*THEN$/ ) ) ) {
			// The THEN block returns, or an ELSE guards the rest.
			let depth = 0;
			for ( let j = i + 1; j < S.length && j < i + 60; j++ ) {
				const t = S[ j ];
				if ( /^IF\s*\(.*\)\s*THEN$/.test( t ) ) {
					depth += 1;
				} else if ( /^END\s*IF$/.test( t ) ) {
					if ( depth === 0 ) {
						break;
					}
					depth -= 1;
				} else if ( depth === 0 && ( t === 'RETURN' || /^ELSE(\s*IF.*)?$/.test( t ) ) ) {
					cond = m[ 1 ];
					break;
				}
			}
		}
		if ( !cond || isIfThen( cond ) ) {
			continue;
		}
		for ( const t of cond.matchAll( /([A-Z][A-Z0-9_]*)\s*(?:\.(EQ|LE|LT)\.|(==|<=|<))\s*(0|1)\b/g ) ) {
			const op = t[ 2 ] || { '==': 'EQ', '<=': 'LE', '<': 'LT' }[ t[ 3 ] ];
			if ( op === 'LT' && t[ 4 ] === '0' ) {
				continue; // N.LT.0 is an argument check
			}
			names.add( t[ 1 ] + ( ( t[ 4 ] === '1' && op !== 'LT' ) ? '<=1' : '' ) );
		}
		for ( const t of cond.matchAll( /MIN\s*\(\s*([A-Z0-9_, ]+)\)\s*\.(?:EQ|LE)\.\s*0/g ) ) {
			t[ 1 ].split( ',' ).forEach( ( d ) => names.add( d.trim() ) );
		}
	}
	// A MINMN-style local stands for its operands.
	for ( const n of [ ...names ] ) {
		if ( /^(MINMN|MINMNK|MN|MINNM)$/.test( n ) ) {
			[ 'M', 'N', 'MN', 'MINMN' ].forEach( ( d ) => names.add( d ) );
			if ( n.endsWith( 'K' ) ) {
				names.add( 'K' );
			}
		}
	}
	return names;
}

/**
* Lists the early returns of a base.js that test a name against 0 or 1.
*
* @param {string} src - base.js source
* @returns {Array<Object>} `{ cond, tests }`
*/
function earlyReturns( src ) {
	const out = [];
	const re = /\n\tif \(([^\n]*)\) \{\n((?:\t\t[^\n]*\n|\n)*?)\t\}/g;
	let m;
	while ( ( m = re.exec( src ) ) ) {
		const cond = m[ 1 ].trim();
		const body = m[ 2 ];
		if ( !/\breturn\b/.test( body ) || /\bthrow\b|return -/.test( body ) || /stride|offset/i.test( cond ) ) {
			continue;
		}
		const tests = [ ...cond.matchAll( /\b([A-Za-z][A-Za-z0-9_]*)\s*(?:===|<=|<)\s*(0|1)\b(?!\.)/g ) ].map( ( t ) => t[ 1 ].toUpperCase() + ( ( t[ 2 ] === '1' ) ? '<=1' : '' ) );
		if ( tests.length ) {
			out.push( { cond, tests } );
		}
	}
	return out;
}

/**
* Finds the candidates: early returns that test a name the reference's quick
* returns do not.
*
* @param {Array<string>} only - routines to limit to (all if empty)
* @returns {Object} routine -> list of conditions
*/
function candidates( only ) {
	const found = {};
	for ( const pkg of [ 'blas', 'lapack' ] ) {
		for ( const r of fs.readdirSync( path.join( ROOT, 'lib', pkg ) ).sort() ) {
			if ( only.length && !only.includes( r ) ) {
				continue;
			}
			const base = path.join( ROOT, 'lib', pkg, r, 'lib', 'base.js' );
			const ref = [ 'SRC', 'BLAS/SRC' ].flatMap( ( d ) => [ '.f', '.f90' ].map( ( e ) => path.join( LAPACK, d, r + e ) ) ).find( ( f ) => fs.existsSync( f ) );
			if ( !ref || !fs.existsSync( base ) ) {
				continue;
			}
			const tested = referenceTests( statements( fs.readFileSync( ref, 'utf8' ), ref.endsWith( '.f90' ) ) );
			for ( const e of earlyReturns( fs.readFileSync( base, 'utf8' ) ) ) {
				if ( e.tests.some( ( t ) => !tested.has( t ) && !tested.has( t.replace( '<=1', '' ) ) ) ) {
					( found[ r ] = found[ r ] || [] ).push( e.cond );
				}
			}
		}
	}
	return found;
}

function main() {
	const args = process.argv.slice( 2 );
	const check = args.includes( '--check' );
	const list = args.includes( '--list' );
	const only = args.filter( ( a ) => !a.startsWith( '--' ) );
	if ( !fs.existsSync( LAPACK ) ) {
		console.error( 'quick-returns: no reference sources at ' + LAPACK + ' (run bin/fetch-reference.sh)' );
		process.exit( 2 );
	}
	const reviewed = JSON.parse( fs.readFileSync( REVIEWED, 'utf8' ) ).routines;
	const found = candidates( only );
	const missing = [];
	const bad = [];
	let total = 0;
	for ( const [ r, conds ] of Object.entries( found ) ) {
		for ( const c of new Set( conds ) ) {
			total += 1;
			const v = reviewed[ r ] && reviewed[ r ][ c ];
			if ( v === undefined ) {
				missing.push( r + ': if ( ' + c + ' ) return' );
			} else if ( !VERDICT.test( v ) ) {
				bad.push( r + ': ' + c + ': verdict must start with ok:, undefined: or helper:' );
			}
			if ( list ) {
				console.log( r + ': if ( ' + c + ' ) return' + ( v ? '  -- ' + v : '' ) );
			}
		}
	}
	const stale = [];
	for ( const [ r, conds ] of Object.entries( reviewed ) ) {
		if ( only.length && !only.includes( r ) ) {
			continue;
		}
		for ( const c of Object.keys( conds ) ) {
			if ( !( found[ r ] || [] ).includes( c ) ) {
				stale.push( r + ': ' + c );
			}
		}
	}
	if ( !list ) {
		missing.forEach( ( m ) => console.log( 'NO VERDICT  ' + m ) );
	}
	bad.forEach( ( m ) => console.log( 'BAD VERDICT ' + m ) );
	stale.forEach( ( m ) => console.log( 'STALE       ' + m + ' (no longer a candidate: remove the verdict)' ) );
	console.log( total + ' early returns test a size the reference does not return on; ' + missing.length + ' without a verdict, ' + stale.length + ' stale verdicts' );
	if ( missing.length ) {
		console.log( 'For each: read the reference at that size (callees included). If it writes nothing the JS skips, record "ok: <why>" in test/quick-returns.reviewed.json; if it writes outputs, fix base.js with a reference test (CONVENTIONS V10).' );
	}
	if ( check && ( missing.length || stale.length || bad.length ) ) {
		process.exit( 1 );
	}
}

main();
