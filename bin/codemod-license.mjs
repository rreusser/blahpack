#!/usr/bin/env node

/**
* Codemod and gate: every file credits this project under MIT (ticket 0131;
* CONVENTIONS F4).
*
* Files scaffolded from stdlib's package template kept stdlib's header
* (`@license Apache-2.0`, "The Stdlib Authors") although nothing in them is
* stdlib's code. This rewrites them to the header the sources carry:
*
*   headers       any comment block with an `@license` tag becomes
*                 `@license MIT`, this project's copyright line and the
*                 package's derived-from notice (BLAS, LAPACK, ARPACK). The
*                 Apache boilerplate is dropped; any other paragraph stays.
*   lib/, types   a module's `lib/*.js` and `docs/types/*` gain the header if
*                 they have none
*   package.json  a module's `license`, `author`, `repository`, `homepage` and
*                 `bugs` name this project; the stdlib template's extra fields
*                 and keywords go
*   summaries     a stray `@license Apache-2.0.` standing in for the summary
*                 (repl.txt, index.d.ts) becomes the routine's JSDoc summary
*
* Never rewritten: the reference sources (data/), build output (dist/, which
* vendors stdlib under its own license), tickets/ (history), lint fixtures,
* and the files in VENDORED, which are another author's code and keep that
* author's notice.
*
* Usage:
*   node bin/codemod-license.mjs [--dry] --all
*   node bin/codemod-license.mjs --check
*
* Rerunning is a no-op. --check (the CI gate) fails while any file would
* change, or names another license or copyright holder.
*/

import fs from 'node:fs';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { createRequire } from 'node:module';

const util = createRequire( import.meta.url )( './conformance/util.js' ); // the header text lives there

const ROOT = path.resolve( import.meta.dirname, '..' );
const argv = process.argv.slice( 2 );
const DRY = argv.includes( '--dry' );
const CHECK = argv.includes( '--check' );
const SELF = 'bin/codemod-license.mjs';

const HOLDER = util.LICENSE_HOLDER;
const REPO = 'https://github.com/rreusser/blahpack';

// Another author's code, kept under that author's notice.
const VENDORED = new Set( [
	'bench/dgemm-opt/variants/upstream-stdlib.js' // stdlib's dgemm, the benchmark's baseline
] );

const SKIP = /^(?:data|dist|tickets|node_modules|coverage|site|env)\/|^lint\/rules\/[^/]+\/fixtures\/|^package-lock\.json$/;
const TEXT = /\.(?:js|mjs|cjs|ts|json|md|sh|py|yml|yaml|txt|html|css)$|^bin\/[^/.]+$/;
const MODULE = /^lib\/(blas|lapack|arpack)\/([^/]+)\/(.+)$/;

// Module files that must carry the header.
const REQUIRED = /^(?:lib\/[^/]+\.js|docs\/types\/[^/]+\.ts)$/;

// A paragraph of an old header that the new one replaces.
const REPLACED = /^(?:@license\b|Copyright \(c\) \d{4}(?:-\d{4})? (?:The Stdlib Authors|Ricky Reusser)\.|Licensed under the Apache License|https?:\/\/www\.apache\.org|Unless required by applicable law|Derived from )/;

// What no file may say.
const FOREIGN = [
	[ /The Stdlib Authors/, 'credits The Stdlib Authors' ],
	[ /@license\s+(?!MIT\b)\S+/, 'carries a license tag other than MIT' ]
];


// HEADERS //

/**
* Rewrites the license header of a file's text.
*
* @param {string} src - file text
* @param {(string|null)} pkg - reference package of the file's module, if any
* @param {boolean} required - whether the file must carry the header
* @returns {string} rewritten text
*/
function header( src, pkg, required ) {
	let n = 0;
	const out = src.replace( /(\/\*\*?|<!--)\n([\s\S]*?)\n?(\*\/|-->)(\n*)/g, ( all, open, text, close, gap ) => {
		const body = text.split( '\n' ).map( ( l ) => ( open === '<!--' ? l : l.replace( /^[ \t]*\*[ \t]?/, '' ) ).trimEnd() );
		const kept = [];
		let first = null;
		let para = [];
		for ( const line of body.concat( '' ) ) {
			if ( line !== '' ) {
				para.push( line );
			} else if ( para.length ) {
				first = first || para[ 0 ].trim();
				if ( !REPLACED.test( para[ 0 ].trim() ) ) {
					kept.push( para );
				}
				para = [];
			}
		}
		// A header opens with a bare tag; `@license Apache-2.0.` as a sentence is a stray summary (see summaries()).
		if ( !/^@license \S+$/.test( first || '' ) || /\.$/.test( first ) ) {
			return all;
		}
		n += 1;
		// Outside a module (bench/ variants), the old header says which reference the file derives from.
		const from = pkg || ( ( text.match( /Derived from (?:the )?(BLAS|LAPACK|ARPACK)\b/ ) || [] )[ 1 ] || '' ).toLowerCase() || null;
		if ( n > 1 && kept.length === 0 ) {
			return ''; // a second, redundant header
		}
		return util.renderComment( open, util.licenseParagraphs( from ).concat( kept ) ) + gap;
	} );
	if ( n === 0 && required ) {
		return util.licenseHeader( pkg ) + '\n\n' + src;
	}
	return out;
}


// PACKAGE.JSON //

/**
* Rewrites a module's package.json to name this project.
*
* @param {string} src - file text
* @returns {string} rewritten text
*/
function packageJson( src ) {
	const p = JSON.parse( src );
	const out = {
		name: p.name,
		version: p.version === '0.0.0' ? '1.0.0' : p.version,
		description: p.description,
		license: 'MIT',
		author: { name: HOLDER, url: 'https://github.com/rreusser' },
		type: p.type,
		main: './lib/index.js',
		types: p.types,
		repository: { type: 'git', url: `git+${REPO}.git` },
		homepage: REPO,
		bugs: { url: `${REPO}/issues` },
		keywords: p.keywords
	};
	const stdlib = p.license !== 'MIT' || ( p.author && p.author.name !== HOLDER );
	if ( !stdlib ) {
		return src;
	}
	out.keywords = p.keywords.filter( ( k ) => k !== 'stdlib' && k !== 'stdmath' );
	return JSON.stringify( out, null, 2 ) + '\n';
}


// STRAY SUMMARIES //

/**
* Returns the summary sentence of a routine's exported function.
*
* @param {string} dir - module directory
* @param {string} routine - routine name
* @returns {string} summary
*/
function summary( dir, routine ) {
	const file = path.join( ROOT, dir, 'lib', routine + '.js' );
	if ( fs.existsSync( file ) ) {
		const src = fs.readFileSync( file, 'utf8' );
		const m = src.match( new RegExp( '/\\*\\*\\n\\* ([^@\\n][^\\n]*)\\n(?:\\*[^\\n]*\\n)*?\\*/\\n(?:export default )?function ' + routine + '\\(' ) );
		if ( m ) {
			return m[ 1 ].trim();
		}
	}
	return JSON.parse( fs.readFileSync( path.join( ROOT, dir, 'package.json' ), 'utf8' ) ).description;
}

/**
* Replaces a license tag standing in for a summary (repl.txt, index.d.ts).
*
* @param {string} src - file text
* @param {string} dir - module directory
* @param {string} routine - routine name
* @returns {string} rewritten text
*/
function summaries( src, dir, routine ) {
	if ( !/@license Apache-2\.0[ .]/.test( src ) ) {
		return src;
	}
	const s = summary( dir, routine ).replace( /\.$/, '' );
	return src
		.replace( /^([ \t]*(?:\* )?)@license Apache-2\.0\.$/gm, `$1${s}.` )
		.replace( /^([ \t]*(?:\* )?)@license Apache-2\.0 using alternative indexing semantics\.$/gm, `$1${s} using alternative indexing semantics.` );
}


// MAIN //

const files = execFileSync( 'git', [ 'ls-files' ], { cwd: ROOT, maxBuffer: 1 << 28 } ).toString().trim().split( '\n' )
	.filter( ( f ) => TEXT.test( f ) && !SKIP.test( f ) && !VENDORED.has( f ) && f !== SELF && fs.existsSync( path.join( ROOT, f ) ) );

const changed = [];
const foreign = [];
for ( const f of files ) {
	const src = fs.readFileSync( path.join( ROOT, f ), 'utf8' );
	const mod = f.match( MODULE );
	const pkg = mod ? mod[ 1 ] : null;
	let out = src;
	if ( mod && mod[ 3 ] === 'package.json' ) {
		out = packageJson( src );
	} else if ( mod && mod[ 3 ] === 'docs/repl.txt' ) {
		out = summaries( src, `lib/${mod[ 1 ]}/${mod[ 2 ]}`, mod[ 2 ] );
	} else if ( /\.(?:js|mjs|cjs|ts|md)$/.test( f ) && ( f.startsWith( 'lib/' ) || f.startsWith( 'bench/' ) ) ) {
		out = header( src, pkg, Boolean( mod ) && REQUIRED.test( mod[ 3 ] ) );
		if ( mod && mod[ 3 ] === 'docs/types/index.d.ts' ) {
			out = summaries( out, `lib/${mod[ 1 ]}/${mod[ 2 ]}`, mod[ 2 ] );
		}
	}
	if ( out !== src ) {
		changed.push( f );
		if ( !CHECK && !DRY ) {
			fs.writeFileSync( path.join( ROOT, f ), out );
		}
	}
	for ( const [ re, what ] of FOREIGN ) {
		// DIFFERENCES.md compares a module with stdlib's, license included.
		if ( !f.endsWith( '/DIFFERENCES.md' ) && re.test( out ) ) {
			foreign.push( `${f}: ${what}` );
		}
	}
}

if ( CHECK ) {
	changed.forEach( ( f ) => console.error( `${f}: license header or authorship is not this project's` ) );
	foreign.forEach( ( l ) => console.error( l ) );
	if ( changed.length || foreign.length ) {
		console.error( `\n${changed.length + foreign.length} problem(s). Fix: node bin/codemod-license.mjs --all (what it cannot rewrite, fix by hand).` );
		process.exit( 1 );
	}
	console.log( `license: ${files.length} files credit ${HOLDER} under MIT` );
} else if ( !argv.includes( '--all' ) ) {
	console.error( 'usage: node bin/codemod-license.mjs [--dry] --all | --check' );
	process.exit( 2 );
} else {
	console.log( `${DRY ? 'would rewrite' : 'rewrote'} ${changed.length} file(s)` );
	foreign.forEach( ( l ) => console.log( `by hand: ${l}` ) );
}
