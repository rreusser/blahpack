#!/usr/bin/env node

/**
* Rewrites the floating-point `Math.max`/`Math.min` calls that
* bin/minmax-sites.mjs reports to `maxnum`/`minnum` from `lib/util.js`
* (CONVENTIONS X9, ticket 0058).
*
* - `Math.max( a, b )` becomes `maxnum( a, b )`; a call with more arguments
*   nests, left to right as Fortran's MAX: `maxnum( maxnum( a, b ), c )`.
* - The import is added, or merged into the file's existing import from
*   `util.js`.
*
* Results stay bit for bit the same on inputs without NaN: `maxnum` and
* `Math.max` differ only when an argument is NaN (both give +0 for +0 and -0).
*
* Usage:
*   node bin/minmax-sites.mjs <routines...> --json > sites.json
*   node bin/codemod-minmax.mjs sites.json
*/

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import * as espree from 'espree';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const PARSE = { 'ecmaVersion': 2022, 'sourceType': 'module', 'range': true, 'loc': true };

/**
* Visits every node of an AST.
*
* @private
* @param {Object} node - node
* @param {Function} fn - callback
*/
function walk( node, fn ) {
	if ( !node || typeof node.type !== 'string' ) {
		return;
	}
	fn( node );
	for ( const key of Object.keys( node ) ) {
		const v = node[ key ];
		if ( Array.isArray( v ) ) {
			v.forEach( ( c ) => walk( c, fn ) );
		} else if ( v && typeof v.type === 'string' && key !== 'parent' ) {
			walk( v, fn );
		}
	}
}

/**
* Rewrites one file.
*
* @private
* @param {string} file - absolute path
* @param {Array<Array<number>>} positions - [ line, column ] of each flagged `Math.` call (1-based)
* @returns {number} number of calls rewritten
*/
function rewrite( file, positions ) {
	let src = fs.readFileSync( file, 'utf8' );
	const want = new Set( positions.map( ( p ) => p[ 0 ] + ':' + p[ 1 ] ) );
	const calls = [];
	walk( espree.parse( src, PARSE ), ( n ) => {
		if ( n.type === 'CallExpression' && n.callee.type === 'MemberExpression' && n.callee.object.name === 'Math' && /^(max|min)$/.test( n.callee.property.name ) ) {
			const key = n.loc.start.line + ':' + ( n.loc.start.column + 1 );
			if ( want.has( key ) ) {
				calls.push( n );
				want.delete( key );
			}
		}
	});
	if ( want.size ) {
		throw new Error( file + ': no Math.max/Math.min call at ' + [ ...want ].join( ', ' ) );
	}
	// Rename the callees, last first, so earlier offsets stay valid.
	calls.sort( ( a, b ) => b.range[ 0 ] - a.range[ 0 ] );
	for ( const c of calls ) {
		const name = ( c.callee.property.name === 'max' ) ? 'maxnum' : 'minnum';
		src = src.slice( 0, c.callee.range[ 0 ] ) + name + src.slice( c.callee.range[ 1 ] );
	}
	// Nest calls with more than two arguments, innermost first, reparsing after each.
	for ( ;; ) {
		let wide = null;
		walk( espree.parse( src, PARSE ), ( n ) => {
			if ( n.type === 'CallExpression' && n.callee.type === 'Identifier' && /^(maxnum|minnum)$/.test( n.callee.name ) && n.arguments.length > 2 ) {
				if ( !wide || n.range[ 0 ] > wide.range[ 0 ] ) {
					wide = n;
				}
			}
		});
		if ( !wide ) {
			break;
		}
		const fn = wide.callee.name;
		const args = wide.arguments.map( ( a ) => src.slice( a.range[ 0 ], a.range[ 1 ] ) );
		let expr = fn + '( ' + args[ 0 ] + ', ' + args[ 1 ] + ' )';
		for ( let i = 2; i < args.length; i++ ) {
			expr = fn + '( ' + expr + ', ' + args[ i ] + ' )';
		}
		src = src.slice( 0, wide.range[ 0 ] ) + expr + src.slice( wide.range[ 1 ] );
	}
	src = addImport( src, file, calls );
	fs.writeFileSync( file, src );
	return calls.length;
}

/**
* Adds `maxnum`/`minnum` to the file's import from `util.js`, or a new import after the last one.
*
* @private
* @param {string} src - source
* @param {string} file - absolute path
* @param {Array<Object>} calls - rewritten calls
* @returns {string} source
*/
function addImport( src, file, calls ) {
	const names = new Set();
	for ( const c of calls ) {
		names.add( ( c.callee.property.name === 'max' ) ? 'maxnum' : 'minnum' );
	}
	const rel = path.relative( path.dirname( file ), path.join( ROOT, 'lib', 'util.js' ) );
	const spec = ( rel.startsWith( '.' ) ? rel : './' + rel ).split( path.sep ).join( '/' );
	const ast = espree.parse( src, PARSE );
	const imports = ast.body.filter( ( n ) => n.type === 'ImportDeclaration' );
	const util = imports.find( ( n ) => n.source.value === spec && n.specifiers.every( ( s ) => s.type === 'ImportSpecifier' ) );
	if ( util ) {
		const have = util.specifiers.map( ( s ) => s.local.name );
		const all = [ ...new Set( [ ...have, ...names ] ) ].sort();
		return src.slice( 0, util.range[ 0 ] ) + 'import { ' + all.join( ', ' ) + ' } from \'' + spec + '\';' + src.slice( util.range[ 1 ] );
	}
	const line = 'import { ' + [ ...names ].sort().join( ', ' ) + ' } from \'' + spec + '\';';
	if ( imports.length ) {
		const first = imports[ 0 ];
		return src.slice( 0, first.range[ 0 ] ) + line + '\n' + src.slice( first.range[ 0 ] );
	}
	// No imports yet: open a MODULES section before the first section that follows it.
	const m = src.match( /^\/\/ (VARIABLES|FUNCTIONS|MAIN) \/\/$/m );
	if ( !m ) {
		throw new Error( file + ': no import or section header to place the util.js import beside' );
	}
	return src.slice( 0, m.index ) + '// MODULES //\n\n' + line + '\n\n\n' + src.slice( m.index );
}

function main( argv ) {
	const data = JSON.parse( fs.readFileSync( argv[ 0 ], 'utf8' ) );
	const byFile = new Map();
	for ( const s of data.flagged ) {
		const m = s.site.match( /^(.*):(\d+):(\d+)$/ );
		const file = path.join( ROOT, m[ 1 ] );
		if ( !byFile.has( file ) ) {
			byFile.set( file, [] );
		}
		byFile.get( file ).push( [ +m[ 2 ], +m[ 3 ] ] );
	}
	let n = 0;
	let failed = 0;
	for ( const [ file, positions ] of byFile ) {
		try {
			n += rewrite( file, positions );
		} catch ( err ) {
			failed += 1;
			console.error( 'skipped ' + path.relative( ROOT, file ) + ': ' + err.message );
		}
	}
	console.log( 'rewrote ' + n + ' calls in ' + ( byFile.size - failed ) + ' files; ' + failed + ' files skipped' );
	if ( failed ) {
		process.exitCode = 1;
	}
}

if ( import.meta.url === 'file://' + process.argv[ 1 ] ) {
	main( process.argv.slice( 2 ) );
}

export { rewrite };
