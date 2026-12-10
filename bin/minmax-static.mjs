#!/usr/bin/env node

/**
* Static check for CONVENTIONS X9: every floating-point MAX/MIN in the
* reference has a `maxnum`/`minnum` in the translation (ticket 0167).
*
* bin/minmax-sites.mjs watches the `Math.max`/`Math.min` calls the tests make,
* so it cannot see a floating-point site that no test reaches, nor a MAX/MIN
* translated as a comparison (`if ( x > s ) { s = x; }`), which keeps a NaN the
* reference drops. This check reads the code instead. For each routine it
* counts, in the reference Fortran, the floating-point MAX and MIN operations
* (a call with k arguments is k-1 binary operations; DMAX1/DMIN1/AMAX1/AMIN1
* count too), and in `lib/base.js` the `maxnum(` and `minnum(` calls, and fails
* a routine whose JS count falls short of the Fortran's, MAX and MIN apart.
*
* Whether a MAX/MIN is floating point is read from the declarations (implicit
* typing otherwise): it is if any argument has a real factor (a real name, a
* real literal, DBLE, SQRT, a real function such as DLAMCH, ABS of a real).
*
* A count is a heuristic: one JS loop or helper can stand for several Fortran
* statements, or a site can live in a shared implementation. A routine whose
* shortfall has been checked site by site against the Fortran is listed in
* test/minmax-static.reviewed.json with the counts it was checked at and why
* they are short; the entry goes stale (and fails `--check`) when either
* count changes, so the explanation is re-read against the new code.
*
* Usage:
*   node bin/minmax-static.mjs [routine ...]   report short routines
*   node bin/minmax-static.mjs --check         exit 1 on an unexplained or stale routine
*   node bin/minmax-static.mjs --list <r>      print each Fortran site and its type
*/

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { statements, declaredTypes, splitTop } from './lib/fortran-order.mjs';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const REF = JSON.parse( fs.readFileSync( path.join( ROOT, 'data', 'reference.json' ), 'utf8' ) );
const LAPACK = path.join( ROOT, 'data', 'lapack-' + REF.lapack );
const REVIEWED = path.join( ROOT, 'test', 'minmax-static.reviewed.json' );

const REAL_INTRINSIC = /^(DBLE|DREAL|REAL|DIMAG|AIMAG|SQRT|DSQRT|LOG|DLOG|LOG10|EXP|DEXP|SIN|COS|ATAN|ATAN2|TAN|DSIGN|DMAX1|DMIN1|AMAX1|AMIN1|HUGE|TINY|EPSILON|RADIX|DIGITS)$/;
const INT_INTRINSIC = /^(INT|NINT|IDINT|LEN|LEN_TRIM|ICHAR|MOD|MAX0|MIN0|IABS|ISIGN|IDNINT|FLOOR|CEILING|EXPONENT)$/;
const KIND_OF_ARG = /^(ABS|DABS|SIGN|MAX|MIN|MOD)$/;
const FMAX = /^(MAX|DMAX1|AMAX1)$/;
const FMIN = /^(MIN|DMIN1|AMIN1)$/;

function implicitType( name ) {
	return /^[I-N]/.test( name ) ? 'integer' : 'real';
}

/**
* Returns whether an expression (blanks removed, upper case) is floating point.
*
* @private
* @param {string} e - expression
* @param {Object} types - declared types
* @returns {boolean} real or complex
*/
function isFloat( e, types ) {
	if ( e === '' ) {
		return false;
	}
	for ( const [ , term ] of splitTop( e, '+-' ) ) {
		for ( const [ , raw ] of splitTop( term.replace( /\*\*/g, '^' ), '*/^' ) ) {
			const f = raw.replace( /^[-+]+/, '' );
			if ( /^\.(TRUE|FALSE)\.$/.test( f ) ) {
				continue;
			}
			if ( /^[0-9]*\.[0-9]*([ED][-+]?[0-9]+)?$/.test( f ) || /^[0-9]+[ED][-+]?[0-9]+$/.test( f ) ) {
				return true;
			}
			if ( /^[0-9]+$/.test( f ) ) {
				continue;
			}
			if ( /^\(.*\)$/.test( f ) ) {
				if ( isFloat( f.slice( 1, -1 ), types ) ) {
					return true;
				}
				continue;
			}
			const m = f.match( /^([A-Z][A-Z0-9_]*)(\((.*)\))?$/ );
			if ( !m ) {
				continue;
			}
			const name = m[ 1 ];
			if ( m[ 2 ] && !( name in types ) ) {
				if ( REAL_INTRINSIC.test( name ) ) {
					return true;
				}
				if ( INT_INTRINSIC.test( name ) ) {
					continue;
				}
				if ( KIND_OF_ARG.test( name ) ) {
					if ( splitTop( m[ 3 ], ',' ).some( ( [ , a ] ) => isFloat( a, types ) ) ) {
						return true;
					}
					continue;
				}
			}
			const t = types[ name ] || implicitType( name );
			if ( t === 'real' || t === 'complex' ) {
				return true;
			}
		}
	}
	return false;
}

/**
* Lists the floating-point MAX/MIN calls in Fortran statements.
*
* @private
* @param {Array<Object>} stmts - statements (from `statements`)
* @param {Object} types - declared types
* @returns {Array<Object>} `{ line, fn, kind, ops, args }`
*/
export function sites( stmts, types ) {
	const out = [];
	for ( const s of stmts ) {
		const t = s.text;
		if ( /^(INTEGER|DOUBLEPRECISION|REAL|COMPLEX|LOGICAL|CHARACTER|INTRINSIC|EXTERNAL|PARAMETER|DATA)/.test( t ) ) {
			continue;
		}
		const re = /(?<![A-Z0-9_])(MAX|MIN|DMAX1|DMIN1|AMAX1|AMIN1)\(/g;
		let m;
		while ( ( m = re.exec( t ) ) !== null ) {
			const start = m.index + m[ 0 ].length;
			let depth = 1;
			let i = start;
			for ( ; i < t.length && depth > 0; i++ ) {
				if ( t[ i ] === '(' ) {
					depth += 1;
				} else if ( t[ i ] === ')' ) {
					depth -= 1;
				}
			}
			const args = splitTop( t.slice( start, i - 1 ), ',' ).map( ( p ) => p[ 1 ] );
			const fn = m[ 1 ];
			const float = /^(DMAX1|DMIN1|AMAX1|AMIN1)$/.test( fn ) || args.some( ( a ) => isFloat( a, types ) );
			if ( float ) {
				out.push( { 'line': s.line, 'fn': fn, 'kind': FMAX.test( fn ) ? 'max' : 'min', 'ops': args.length - 1, 'args': args } );
			}
			re.lastIndex = start;
		}
	}
	return out;
}

/**
* Counts `maxnum(` and `minnum(` calls in JS source, comments removed.
*
* @private
* @param {string} src - JS source
* @returns {Object} `{ max, min }`
*/
function jsCounts( src ) {
	const code = src.replace( /\/\*[\s\S]*?\*\//g, '' ).replace( /\/\/.*$/gm, '' );
	return {
		'max': ( code.match( /\bmaxnum\s*\(/g ) || [] ).length,
		'min': ( code.match( /\bminnum\s*\(/g ) || [] ).length
	};
}

function referenceFile( r ) {
	return [ 'SRC', 'BLAS/SRC' ].flatMap( ( d ) => [ '.f', '.f90' ].map( ( e ) => path.join( LAPACK, d, r + e ) ) ).find( ( f ) => fs.existsSync( f ) );
}

/**
* Compares one routine's Fortran and JS counts.
*
* @param {string} r - routine
* @param {string} base - path to lib/base.js
* @returns {(Object|null)} `{ routine, fortran: {max,min}, js: {max,min}, sites }`, or null without a reference
*/
export function compare( r, base ) {
	const ref = referenceFile( r );
	if ( !ref ) {
		return null;
	}
	const stmts = statements( fs.readFileSync( ref, 'utf8' ), ref.endsWith( '.f90' ) );
	const list = sites( stmts, declaredTypes( stmts ) );
	const fortran = { 'max': 0, 'min': 0 };
	for ( const s of list ) {
		fortran[ s.kind ] += s.ops;
	}
	return { 'routine': r, 'fortran': fortran, 'js': jsCounts( fs.readFileSync( base, 'utf8' ) ), 'sites': list };
}

function modules( only ) {
	const out = [];
	for ( const pkg of [ 'blas', 'lapack' ] ) {
		for ( const r of fs.readdirSync( path.join( ROOT, 'lib', pkg ) ).sort() ) {
			const base = path.join( ROOT, 'lib', pkg, r, 'lib', 'base.js' );
			if ( ( only.length && !only.includes( r ) ) || !fs.existsSync( base ) ) {
				continue;
			}
			out.push( [ r, base ] );
		}
	}
	return out;
}

function short( c ) {
	return c.js.max < c.fortran.max || c.js.min < c.fortran.min;
}

function counts( c ) {
	return 'max ' + c.js.max + '/' + c.fortran.max + ', min ' + c.js.min + '/' + c.fortran.min;
}

function main( argv ) {
	const check = argv.includes( '--check' );
	const list = argv.includes( '--list' );
	const only = argv.filter( ( a ) => !a.startsWith( '--' ) );
	const reviewed = fs.existsSync( REVIEWED ) ? JSON.parse( fs.readFileSync( REVIEWED, 'utf8' ) ).routines : {};
	let bad = 0;
	let nShort = 0;
	let n = 0;
	for ( const [ r, base ] of modules( only ) ) {
		const c = compare( r, base );
		if ( !c ) {
			continue;
		}
		n += 1;
		if ( list ) {
			console.log( r + ': ' + counts( c ) + ' (js/fortran)' );
			for ( const s of c.sites ) {
				console.log( '  line ' + s.line + ': ' + s.fn + '(' + s.args.join( ', ' ) + ')' );
			}
			continue;
		}
		const entry = reviewed[ r ];
		const now = { 'fortran': [ c.fortran.max, c.fortran.min ], 'js': [ c.js.max, c.js.min ] };
		if ( !short( c ) ) {
			if ( entry ) {
				bad += 1;
				console.log( 'STALE     ' + r + ': no longer short (' + counts( c ) + '); remove its entry' );
			}
			continue;
		}
		nShort += 1;
		if ( entry && JSON.stringify( entry.fortran ) === JSON.stringify( now.fortran ) && JSON.stringify( entry.js ) === JSON.stringify( now.js ) ) {
			continue;
		}
		bad += 1;
		console.log( ( entry ? 'STALE     ' : 'SHORT     ' ) + r + ': ' + counts( c ) + ' (js/fortran)' + ( entry ? '; reviewed at js ' + entry.js + ', fortran ' + entry.fortran : '' ) );
	}
	for ( const r of Object.keys( reviewed ) ) {
		if ( !only.length && !modules( [ r ] ).length ) {
			bad += 1;
			console.log( 'STALE     ' + r + ': no such module' );
		}
	}
	if ( !list ) {
		console.error( n + ' routines, ' + nShort + ' short of the reference\'s floating-point MAX/MIN, ' + bad + ' unexplained or stale' );
	}
	process.exitCode = ( check && bad ) ? 1 : 0;
}

if ( process.argv[ 1 ] && import.meta.url === pathToFileURL( process.argv[ 1 ] ).href ) {
	main( process.argv.slice( 2 ) );
}
