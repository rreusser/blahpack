#!/usr/bin/env node

/**
* Codemod: move each layout wrapper's workspace allocation (`if ( WORK ===
* null ) { WORK = new … }`) into a shared `lib/workspace.js` (step 5a of
* docs/ndarray-layer.md; ticket 0111).
*
* The ndarray-object form (step 5b) must allocate exactly
* what the layout wrapper allocates when a workspace is `null`. Rather than
* generate a second copy of each sizing rule, both call one function:
*
*     function workspace( jobvl, N, work, rwork ) {
*         if ( work === null || work === void 0 ) { work = new … }
*         if ( rwork === null || rwork === void 0 ) { … }
*         return { 'work': work, 'rwork': rwork };
*     }
*
* and the wrapper's branches become
*
*     ( { work, rwork } = workspace( jobvl, N, work, rwork ) );
*
* The branches are moved verbatim. Along with them go whatever they read:
*
*   - imports, module constants and module functions (copied; removed from
*     the wrapper when nothing there reads them any more);
*   - wrapper locals computed before the branches (`const k = min( M, N )`,
*     the order/LD stride setup): each top-level statement that assigns one
*     is copied, with its own inputs, recursively. These statements only
*     compute values; one that throws or returns is not copied, and the
*     module is skipped;
*   - locals the branches assign (`lwork = …; WORK = new Float64Array( lwork )`)
*     are declared in the helper; a module where one is read after the
*     branches is skipped.
*
* The helper's parameters are the wrapper parameters it reads, in wrapper
* order, with the wrapper's own JSDoc for each.
*
* Anything outside these shapes is reported and left alone. Rerunning is a
* no-op (a migrated wrapper has no top-level null branch left).
*
* Usage:
*   node bin/codemod-workspace-helper.mjs [--dry] --all
*   node bin/codemod-workspace-helper.mjs [--dry] <routine> [...]
*   node bin/codemod-workspace-helper.mjs --check   exit 1 if a wrapper still allocates in place
*/

import fs from 'node:fs';
import path from 'node:path';
import * as espree from 'espree';
import * as eslintScope from 'eslint-scope';
import * as vk from 'eslint-visitor-keys';

const ROOT = path.resolve( import.meta.dirname, '..' );
const argv = process.argv.slice( 2 );
const DRY = argv.includes( '--dry' );
const CHECK = argv.includes( '--check' );
const ALL = argv.includes( '--all' );
const only = new Set( argv.filter( ( a ) => !a.startsWith( '-' ) ) );
const PARSE = { ecmaVersion: 2024, sourceType: 'module', range: true, comment: true, loc: true };

// Wrappers whose allocation is not a top-level null branch of the shape
// above; each is listed with why, and --check accepts it.
const EXEMPT = {
	ztgsen: 'the null checks are nested inside the ijob/wantq branches'
};

function modules() {
	const out = [];
	for ( const pkg of [ 'blas', 'lapack', 'arpack' ] ) {
		const dir = path.join( ROOT, 'lib', pkg );
		if ( !fs.existsSync( dir ) ) {
			continue;
		}
		for ( const r of fs.readdirSync( dir ).sort() ) {
			const file = path.join( dir, r, 'lib', `${r}.js` );
			if ( fs.existsSync( file ) ) {
				out.push( { pkg, routine: r, file, out: path.join( dir, r, 'lib', 'workspace.js' ) } );
			}
		}
	}
	return out;
}

// Visit every node below `n` (skipping the nodes in `skip`).
function walk( n, f, parent, skip ) {
	if ( !n || typeof n.type !== 'string' || ( skip && skip.has( n ) ) ) {
		return;
	}
	f( n, parent );
	for ( const k of vk.KEYS[ n.type ] || [] ) {
		const c = n[ k ];
		if ( Array.isArray( c ) ) {
			c.forEach( ( x ) => walk( x, f, n, skip ) );
		} else {
			walk( c, f, n, skip );
		}
	}
}

// `X === null`, `X === void 0`, or an `||` of those on one identifier: X.
function nullTest( t ) {
	if ( t.type === 'LogicalExpression' && t.operator === '||' ) {
		const a = nullTest( t.left );
		return ( a && a === nullTest( t.right ) ) ? a : null;
	}
	if ( t.type === 'BinaryExpression' && ( t.operator === '===' || t.operator === '==' ) && t.left.type === 'Identifier' ) {
		const r = t.right;
		if ( ( r.type === 'Literal' && r.value === null ) || ( r.type === 'UnaryExpression' && r.operator === 'void' ) || ( r.type === 'Identifier' && r.name === 'undefined' ) ) {
			return t.left.name;
		}
	}
	return null;
}

// A null branch that allocates: it assigns its parameter something other
// than `null` (`if ( work === void 0 ) { work = null; }` only normalizes).
function isBranch( s ) {
	if ( s.type !== 'IfStatement' || s.alternate ) {
		return false;
	}
	const x = nullTest( s.test );
	if ( x === null ) {
		return false;
	}
	let allocates = false;
	walk( s.consequent, ( n ) => {
		if ( n.type === 'AssignmentExpression' && n.left.type === 'Identifier' && n.left.name === x && !( n.right.type === 'Literal' && n.right.value === null ) ) {
			allocates = true;
		}
	} );
	return allocates;
}

// Identifiers a node reads or writes (not property names), and those it assigns.
function names( node, skip ) {
	const used = new Set();
	const assigned = new Set();
	const declared = new Set();
	walk( node, ( n, p ) => {
		if ( n.type === 'VariableDeclarator' ) {
			walk( n.id, ( m ) => m.type === 'Identifier' && declared.add( m.name ) );
		}
		if ( n.type === 'AssignmentExpression' || n.type === 'UpdateExpression' ) {
			walk( n.left || n.argument, ( m, q ) => {
				if ( m.type === 'Identifier' && !( q && q.type === 'MemberExpression' && q.property === m && !q.computed ) && !( q && q.type === 'MemberExpression' ) ) {
					assigned.add( m.name );
				}
			} );
		}
		if ( n.type !== 'Identifier' ) {
			return;
		}
		if ( p && p.type === 'MemberExpression' && p.property === n && !p.computed ) {
			return;
		}
		if ( p && p.type === 'Property' && p.key === n && !p.computed && !p.shorthand ) {
			return;
		}
		used.add( n.name );
	}, null, skip );
	for ( const d of declared ) {
		assigned.delete( d );
	}
	return { used, assigned, declared };
}

function hasExit( node ) {
	let found = false;
	walk( node, ( n ) => {
		if ( n.type === 'ThrowStatement' || n.type === 'ReturnStatement' ) {
			found = true;
		}
	} );
	return found;
}

// The text of a statement plus its own leading comment lines, by line.
function lineSpan( src, start, end ) {
	const a = src.lastIndexOf( '\n', start - 1 ) + 1;
	let b = src.indexOf( '\n', end );
	b = ( b < 0 ) ? src.length : b + 1;
	return [ a, b ];
}

// Leading comments of a statement: comments between the previous statement
// (or the block's `{`) and it.
function leadingStart( src, comments, prevEnd, stmt ) {
	let start = stmt.range[ 0 ];
	for ( const c of comments.slice().reverse() ) {
		// Only a comment on lines of its own: one after code on the same line
		// (`const otau = …; // TAU has …`) belongs to that code.
		const ownLine = /^[ \t]*$/.test( src.slice( src.lastIndexOf( '\n', c.range[ 0 ] - 1 ) + 1, c.range[ 0 ] ) );
		if ( c.range[ 1 ] <= start && c.range[ 0 ] >= prevEnd && ownLine && /^\s*$/.test( src.slice( c.range[ 1 ], start ) ) ) {
			start = c.range[ 0 ];
		}
	}
	return start;
}

// JSDoc `@param` entries of a block comment, by name (each with its
// continuation lines).
function paramDocs( comment ) {
	const out = {};
	const lines = comment.split( '\n' );
	for ( let i = 0; i < lines.length; i++ ) {
		const m = /^\s*\*\s*@param\s+\{[^}]*\}\s+\[?([\w$]+)/.exec( lines[ i ] );
		if ( !m ) {
			continue;
		}
		const block = [ lines[ i ] ];
		for ( let j = i + 1; j < lines.length && !/^\s*\*\s*@/.test( lines[ j ] ) && !/^\s*\*\/?\s*$/.test( lines[ j ] ); j++ ) {
			block.push( lines[ j ] );
		}
		out[ m[ 1 ] ] = block.join( '\n' );
	}
	return out;
}

function fail( reason ) {
	const e = new Error( reason );
	e.skip = true;
	throw e;
}

function migrate( m ) {
	const src = fs.readFileSync( m.file, 'utf8' );
	const ast = espree.parse( src, PARSE );
	const exp = ast.body.find( ( s ) => s.type === 'ExportDefaultDeclaration' );
	const name = exp && exp.declaration.type === 'Identifier' ? exp.declaration.name : null;
	const fn = ast.body.find( ( s ) => s.type === 'FunctionDeclaration' && s.id.name === name );
	if ( !fn ) {
		fail( 'no exported function declaration' );
	}
	const body = fn.body.body;
	const idx = body.map( ( s, i ) => ( isBranch( s ) ? i : -1 ) ).filter( ( i ) => i >= 0 );
	let nested = false;
	walk( fn.body, ( n ) => {
		if ( isBranch( n ) && !body.includes( n ) ) {
			nested = true;
		}
	} );
	if ( !idx.length ) {
		if ( nested && !EXEMPT[ m.routine ] ) {
			fail( 'null checks only below the top level' );
		}
		return null;
	}
	if ( src.includes( "from './workspace.js'" ) ) {
		fail( 'already imports ./workspace.js but still has a null branch' );
	}
	const params = fn.params.map( ( p ) => {
		if ( p.type !== 'Identifier' ) {
			fail( 'non-identifier parameter' );
		}
		return p.name;
	} );
	const branches = idx.map( ( i ) => body[ i ] );
	const tested = branches.map( ( s ) => nullTest( s.test ) );
	if ( tested.some( ( t ) => !params.includes( t ) ) ) {
		fail( 'a null branch tests a non-parameter' );
	}
	if ( new Set( tested ).size !== tested.length ) {
		fail( 'two null branches test the same parameter' );
	}
	const first = idx[ 0 ];
	const last = idx[ idx.length - 1 ];

	// Module-level declarations, by name.
	const top = new Map();
	for ( const s of ast.body ) {
		if ( s.type === 'ImportDeclaration' ) {
			s.specifiers.forEach( ( x ) => top.set( x.local.name, { kind: 'import', node: s, spec: x } ) );
		} else if ( s.type === 'VariableDeclaration' ) {
			s.declarations.forEach( ( d ) => top.set( d.id.name, { kind: 'var', node: s, decl: d } ) );
		} else if ( s.type === 'FunctionDeclaration' && s !== fn ) {
			top.set( s.id.name, { kind: 'function', node: s } );
		}
	}
	if ( top.has( 'workspace' ) || params.includes( 'workspace' ) ) {
		fail( 'already has an identifier named workspace' );
	}

	// Wrapper locals: declared by a top-level `let`/`const` of the function.
	const locals = new Map();
	body.forEach( ( s, i ) => {
		if ( s.type === 'VariableDeclaration' ) {
			s.declarations.forEach( ( d ) => locals.set( d.id.name, { stmt: i, kind: s.kind, init: !!d.init } ) );
		}
	} );

	const bnames = branches.map( ( s ) => names( s ) );
	const needed = new Set();
	const branchAssigned = new Set();
	bnames.forEach( ( n ) => {
		n.used.forEach( ( x ) => needed.add( x ) );
		n.assigned.forEach( ( x ) => branchAssigned.add( x ) );
	} );
	for ( const x of branchAssigned ) {
		if ( !tested.includes( x ) && !locals.has( x ) ) {
			fail( `a null branch assigns ${x}, neither its tested parameter nor a local` );
		}
	}
	// Locals a branch assigns, other than the tested parameters: declared in
	// the helper. One read after the branches would no longer see the value.
	const ownLocals = [ ...branchAssigned ].filter( ( x ) => !tested.includes( x ) );
	for ( const x of ownLocals ) {
		if ( locals.get( x ).init ) {
			fail( `a null branch assigns ${x}, which is initialized where it is declared` );
		}
		for ( let i = 0; i < body.length; i++ ) {
			if ( idx.includes( i ) || ( body[ i ].type === 'VariableDeclaration' && i === locals.get( x ).stmt ) ) {
				continue;
			}
			if ( names( body[ i ] ).used.has( x ) ) {
				fail( `${x} is assigned in a null branch and also used outside the branches` );
			}
		}
	}

	// Statements between the first and last branch stay in the wrapper and
	// now run before the allocation: they must not read a tested parameter
	// or touch anything the branches read.
	for ( let i = first + 1; i < last; i++ ) {
		if ( idx.includes( i ) ) {
			continue;
		}
		const n = names( body[ i ] );
		if ( tested.some( ( t ) => n.used.has( t ) ) ) {
			fail( 'a statement between the null branches reads a workspace parameter' );
		}
		if ( [ ...n.assigned, ...n.declared ].some( ( x ) => needed.has( x ) ) ) {
			fail( 'a statement between the null branches assigns something they read' );
		}
	}

	// Close over the wrapper locals the branches read: copy, in order, every
	// statement before the first branch that assigns one, and what it reads.
	// Inside a copied compound statement (the order/LD stride setup), plain
	// assignments to locals nothing needs are left out. What is needed grows
	// as statements are copied, so this repeats until it stops growing.
	const target = new Set( [ ...needed ].filter( ( x ) => locals.has( x ) && !ownLocals.includes( x ) ) );
	let copied;
	for ( let size = -1; size !== target.size; ) {
		size = target.size;
		copied = new Map(); // statement index -> nodes left out of it
		const queue = [ ...target ];
		const done = new Set();
		while ( queue.length ) {
			const x = queue.shift();
			if ( done.has( x ) ) {
				continue;
			}
			done.add( x );
			let found = false;
			for ( let i = 0; i < first; i++ ) {
				const s = body[ i ];
				const all = names( s );
				const defines = all.assigned.has( x ) || ( s.type === 'VariableDeclaration' && all.declared.has( x ) && locals.get( x ).init );
				if ( !defines ) {
					continue;
				}
				if ( hasExit( s ) ) {
					fail( `${x} is computed in a statement that throws or returns` );
				}
				found = true;
				if ( copied.has( i ) ) {
					continue;
				}
				const skip = new Set();
				if ( s.type !== 'VariableDeclaration' ) {
					walk( s, ( n ) => {
						if ( n !== s && n.type === 'ExpressionStatement' && n.expression.type === 'AssignmentExpression' && n.expression.operator === '=' && n.expression.left.type === 'Identifier' && !target.has( n.expression.left.name ) && !hasCall( n.expression.right ) ) {
							skip.add( n );
						}
					} );
				}
				copied.set( i, skip );
				const n = names( s, skip );
				for ( const a of n.assigned ) {
					if ( params.includes( a ) ) {
						fail( `a statement computing ${x} reassigns parameter ${a}` );
					}
				}
				for ( const y of n.used ) {
					if ( locals.has( y ) && !ownLocals.includes( y ) ) {
						target.add( y );
						queue.push( y );
					}
				}
			}
			if ( !found ) {
				fail( `local ${x} read by a null branch is never computed before the branches` );
			}
		}
	}
	const copiedIdx = [ ...copied.keys() ].sort( ( a, b ) => a - b );
	const copiedNames = ( i ) => names( body[ i ], copied.get( i ) );
	for ( const i of copiedIdx ) {
		copiedNames( i ).used.forEach( ( y ) => needed.add( y ) );
	}
	// Locals the copied statements assign (but do not declare) need a `let`.
	const helperLocals = new Map();
	for ( const i of copiedIdx ) {
		const s = body[ i ];
		if ( s.type === 'VariableDeclaration' ) {
			if ( s.declarations.some( ( d ) => !d.init || !target.has( d.id.name ) ) ) {
				fail( `a copied declaration also declares something the branches do not read: ${src.slice( ...s.range )}` );
			}
			continue;
		}
		for ( const a of copiedNames( i ).assigned ) {
			if ( !locals.has( a ) ) {
				fail( `a copied statement assigns ${a}, not a wrapper local` );
			}
			helperLocals.set( a, true );
		}
	}
	for ( const x of ownLocals ) {
		helperLocals.set( x, true );
	}

	// Module declarations the helper needs, transitively through module
	// functions and constants.
	const moduleNeeds = new Set();
	const mq = [ ...needed ].filter( ( x ) => top.has( x ) );
	for ( const i of copiedIdx ) {
		copiedNames( i ).used.forEach( ( x ) => top.has( x ) && mq.push( x ) );
	}
	while ( mq.length ) {
		const x = mq.shift();
		if ( moduleNeeds.has( x ) ) {
			continue;
		}
		moduleNeeds.add( x );
		const t = top.get( x );
		if ( t.kind !== 'import' ) {
			names( t.kind === 'var' ? t.decl : t.node ).used.forEach( ( y ) => top.has( y ) && y !== x && mq.push( y ) );
		}
	}
	const usedParams = params.filter( ( p ) => needed.has( p ) );
	for ( const x of needed ) {
		if ( !params.includes( x ) && !top.has( x ) && !locals.has( x ) && !bnames.some( ( n ) => n.declared.has( x ) ) && !( x in globalThis ) ) {
			fail( `a null branch reads ${x}, which is not a parameter, local, module name or global` );
		}
	}

	// ---- The helper. ----
	const license = src.slice( 0, ast.body[ 0 ].range[ 0 ] ).match( /^\/\*\*[\s\S]*?\*\// );
	if ( !license ) {
		fail( 'no license header' );
	}
	const disable = ( /^\/\* eslint-disable [^*]*\*\/$/m.exec( src.slice( 0, ast.body[ 0 ].range[ 0 ] ) ) || [] )[ 0 ];
	const text = ( n ) => src.slice( ...n.range );
	const imports = [];
	const vars = [];
	const funcs = [];
	const emitted = new Set();
	for ( const s of ast.body ) {
		if ( s.type === 'ImportDeclaration' ) {
			const sp = s.specifiers.filter( ( x ) => moduleNeeds.has( x.local.name ) );
			if ( !sp.length ) {
				continue;
			}
			if ( sp.length === s.specifiers.length ) {
				imports.push( text( s ) );
			} else if ( sp.every( ( x ) => x.type === 'ImportSpecifier' ) ) {
				imports.push( `import { ${sp.map( text ).join( ', ' )} } from ${text( s.source )};` );
			} else {
				fail( 'partial copy of an import with a default specifier' );
			}
		} else if ( s.type === 'VariableDeclaration' && s !== fn ) {
			const ds = s.declarations.filter( ( d ) => moduleNeeds.has( d.id.name ) );
			if ( !ds.length || emitted.has( s ) ) {
				continue;
			}
			emitted.add( s );
			const start = leadingStart( src, ast.comments, 0, s );
			let t = ( ds.length === s.declarations.length ) ? src.slice( start, s.range[ 1 ] ) : `${s.kind} ${ds.map( text ).join( ', ' )};`;
			// Keep a trailing same-line comment (`const TSIZE = 4160; // …`).
			const eol = src.indexOf( '\n', s.range[ 1 ] );
			const tail = src.slice( s.range[ 1 ], eol < 0 ? src.length : eol );
			if ( /^\s*\/\//.test( tail ) && ds.length === s.declarations.length ) {
				t += tail;
			}
			vars.push( t.replace( /^\s*\/\/ (?:VARIABLES|MODULES|FUNCTIONS|MAIN) \/\/\s*/, '' ) );
		} else if ( s.type === 'FunctionDeclaration' && s !== fn && moduleNeeds.has( s.id.name ) ) {
			const start = leadingStart( src, ast.comments, 0, s );
			funcs.push( src.slice( start, s.range[ 1 ] ).replace( /^\s*\/\/ (?:VARIABLES|MODULES|FUNCTIONS|MAIN) \/\/\s*/, '' ) );
		}
	}
	const fnDoc = ast.comments.filter( ( c ) => c.type === 'Block' && c.value.startsWith( '*' ) && c.range[ 1 ] <= fn.range[ 0 ] ).pop();
	const docs = fnDoc ? paramDocs( src.slice( ...fnDoc.range ) ) : {};
	// Each returned array's type: its @param type without `null`/`undefined`,
	// so tsc types what the wrapper destructures.
	const arrayType = ( p ) => {
		const m = /@param\s+\{([^}]*)\}/.exec( docs[ p ] || '' );
		if ( !m ) {
			fail( `the wrapper JSDoc has no @param type for ${p}` );
		}
		const parts = m[ 1 ].replace( /^\?/, '' ).replace( /^\((.*)\)$/, '$1' ).split( '|' ).map( ( x ) => x.trim() ).filter( ( x ) => x !== 'null' && x !== 'undefined' );
		if ( !parts.length ) {
			fail( `the @param type of ${p} is only null` );
		}
		return parts.join( '|' );
	};
	const retType = `{${tested.map( ( t ) => `${t}: ${arrayType( t )}` ).join( ', ' )}}`;
	for ( const p of usedParams ) {
		if ( !docs[ p ] ) {
			fail( `the wrapper JSDoc has no @param for ${p}` );
		}
	}
	const stmtText = ( i, prevEnd ) => {
		const s = body[ i ];
		const [ a, b ] = lineSpan( src, leadingStart( src, ast.comments, prevEnd, s ), s.range[ 1 ] );
		return src.slice( a, b ).replace( /\n$/, '' );
	};
	const prevEnd = ( i ) => ( i === 0 ? fn.body.range[ 0 ] + 1 : body[ i - 1 ].range[ 1 ] );
	const helperBody = [];
	if ( helperLocals.size ) {
		helperBody.push( `\tlet ${[ ...helperLocals.keys() ].join( ', ' )};\n` );
	}
	for ( const i of copiedIdx ) {
		const s = body[ i ];
		const [ a ] = lineSpan( src, leadingStart( src, ast.comments, prevEnd( i ), s ), s.range[ 1 ] );
		const cuts = [ ...copied.get( i ) ].map( ( n ) => lineSpan( src, n.range[ 0 ], n.range[ 1 ] ) ).map( ( [ x, y ] ) => [ x - a, y - a, '' ] );
		helperBody.push( applyEdits( stmtText( i, prevEnd( i ) ) + '\n', cuts ).replace( /\n$/, '' ) );
	}
	for ( const i of idx ) {
		helperBody.push( stmtText( i, prevEnd( i ) ) );
	}
	const ret = `\treturn {\n${tested.map( ( t, k ) => `\t\t'${t}': ${t}${k < tested.length - 1 ? ',' : ''}` ).join( '\n' )}\n\t};`;
	const sections = [ license[ 0 ], '' ];
	if ( disable ) {
		sections.push( disable, '' );
	}
	if ( imports.length ) {
		sections.push( '// MODULES //', '', ...imports, '', '' );
	}
	if ( vars.length ) {
		sections.push( '// VARIABLES //', '', ...vars, '', '' );
	}
	if ( funcs.length ) {
		sections.push( '// FUNCTIONS //', '', funcs.join( '\n\n' ), '', '' );
	}
	sections.push(
		'// MAIN //',
		'',
		'/**',
		`* Allocates each workspace array \`${name}\` was given as \`null\`, at the size its layout wrapper uses.`,
		'*',
		'* @private',
		...usedParams.map( ( p ) => docs[ p ] ),
		`* @returns {${retType}} the workspace arrays (${tested.map( ( t ) => `\`${t}\`` ).join( ', ' )}), each as given or newly allocated`,
		'*/',
		`function workspace( ${usedParams.join( ', ' )} ) {`,
		helperBody.join( '\n' ),
		ret,
		'}',
		'',
		'',
		'// EXPORTS //',
		'',
		'export default workspace;',
		''
	);
	const helper = sections.join( '\n' );

	// ---- The wrapper. ----
	const edits = [];
	const call = `\t( { ${tested.join( ', ' )} } = workspace( ${usedParams.join( ', ' )} ) );\n`;
	for ( const i of idx ) {
		const [ a, b ] = lineSpan( src, leadingStart( src, ast.comments, prevEnd( i ), body[ i ] ), body[ i ].range[ 1 ] );
		edits.push( [ a, b, i === last ? call : '' ] );
	}
	const lastImport = ast.body.filter( ( s ) => s.type === 'ImportDeclaration' ).pop();
	if ( !lastImport ) {
		fail( 'no import to add ./workspace.js after' );
	}
	edits.push( [ lastImport.range[ 1 ], lastImport.range[ 1 ], "\nimport workspace from './workspace.js';" ] );
	let out = applyEdits( src, edits );
	out = prune( out, name );
	return { helper, wrapper: out, params: usedParams, tested };
}

function applyEdits( src, edits ) {
	let out = src;
	for ( const [ a, b, t ] of edits.sort( ( x, y ) => y[ 0 ] - x[ 0 ] ) ) {
		out = out.slice( 0, a ) + t + out.slice( b );
	}
	return out;
}

// Remove what nothing reads any more: import specifiers, module constants
// and functions, and the wrapper's own locals (declarators whose
// initializer, if any, is a plain computation), until nothing changes.
function prune( src, name ) {
	for ( let pass = 0; pass < 20; pass++ ) {
		const ast = espree.parse( src, PARSE );
		const sm = eslintScope.analyze( ast, { ecmaVersion: 2024, sourceType: 'module' } );
		const edits = [];
		// Unread, and written (if at all) only by its own initializer.
		const unused = ( v ) => v.references.every( ( r ) => !r.isRead() && r.init );
		const moduleScope = sm.scopes.find( ( s ) => s.type === 'module' );
		const fnNode = ast.body.find( ( s ) => s.type === 'FunctionDeclaration' && s.id.name === name );
		const fnScope = sm.acquire( fnNode );
		const dead = new Set();
		for ( const v of [ ...moduleScope.variables, ...fnScope.variables ] ) {
			if ( v.name === name || v.name === 'arguments' || v.defs.some( ( d ) => d.type === 'Parameter' ) ) {
				continue;
			}
			if ( unused( v ) ) {
				dead.add( v.defs[ 0 ].node );
			}
		}
		if ( !dead.size ) {
			return src;
		}
		const statements = [ ...ast.body, ...fnNode.body.body ];
		for ( const s of statements ) {
			if ( s.type === 'ImportDeclaration' ) {
				const keep = s.specifiers.filter( ( x ) => !dead.has( x ) );
				if ( keep.length === s.specifiers.length ) {
					continue;
				}
				const [ a, b ] = lineSpan( src, s.range[ 0 ], s.range[ 1 ] );
				if ( !keep.length ) {
					edits.push( [ a, b, '' ] );
				} else if ( keep.every( ( x ) => x.type === 'ImportSpecifier' ) ) {
					edits.push( [ s.range[ 0 ], s.range[ 1 ], `import { ${keep.map( ( x ) => src.slice( ...x.range ) ).join( ', ' )} } from ${src.slice( ...s.source.range )};` ] );
				}
			} else if ( s.type === 'VariableDeclaration' ) {
				const keep = s.declarations.filter( ( d ) => !dead.has( d ) );
				if ( keep.length === s.declarations.length ) {
					continue;
				}
				if ( !keep.length ) {
					const prev = statements[ statements.indexOf( s ) - 1 ];
					// Also the comment lines directly above it.
					const start = leadingStart( src, ast.comments, prev ? prev.range[ 1 ] : 0, s );
					edits.push( [ lineSpan( src, start, start )[ 0 ], lineSpan( src, s.range[ 1 ], s.range[ 1 ] )[ 1 ], '' ] );
				} else {
					edits.push( [ s.range[ 0 ], s.range[ 1 ], `${s.kind} ${keep.map( ( d ) => src.slice( ...d.range ) ).join( ', ' )};` ] );
				}
			} else if ( s.type === 'FunctionDeclaration' && dead.has( s ) ) {
				const prev = statements[ statements.indexOf( s ) - 1 ];
				const start = leadingStart( src, ast.comments, prev ? prev.range[ 1 ] : 0, s );
				edits.push( [ lineSpan( src, start, start )[ 0 ], lineSpan( src, s.range[ 1 ], s.range[ 1 ] )[ 1 ], '' ] );
			}
		}
		if ( !edits.length ) {
			return src;
		}
		src = applyEdits( src, edits );
		// An emptied section (`// VARIABLES //` followed by nothing) goes too.
		src = src.replace( /\/\/ (VARIABLES|FUNCTIONS) \/\/\s*\n(?=\s*\/\/ [A-Z]+ \/\/)/g, '' ).replace( /\n{4,}/g, '\n\n\n' );
	}
	return src;
}

function hasCall( n ) {
	let found = false;
	walk( n, ( m ) => {
		if ( m.type === 'CallExpression' || m.type === 'NewExpression' ) {
			found = true;
		}
	} );
	return found;
}

// ---- Driver. ----

if ( CHECK ) {
	const left = [];
	for ( const m of modules() ) {
		if ( EXEMPT[ m.routine ] ) {
			continue;
		}
		const src = fs.readFileSync( m.file, 'utf8' );
		const ast = espree.parse( src, PARSE );
		const exp = ast.body.find( ( s ) => s.type === 'ExportDefaultDeclaration' );
		const fn = exp && ast.body.find( ( s ) => s.type === 'FunctionDeclaration' && exp.declaration.type === 'Identifier' && s.id.name === exp.declaration.name );
		if ( fn && fn.body.body.some( isBranch ) ) {
			left.push( `${m.pkg}/${m.routine}` );
		}
	}
	if ( left.length ) {
		console.error( `${left.length} wrapper(s) still allocate a null workspace in place (fix: node bin/codemod-workspace-helper.mjs --all):\n  ${left.slice( 0, 20 ).join( '\n  ' )}` );
		process.exit( 1 );
	}
	console.log( 'every layout wrapper allocates through lib/workspace.js' );
	process.exit( 0 );
}
if ( !ALL && only.size === 0 ) {
	console.error( 'usage: node bin/codemod-workspace-helper.mjs [--dry] (--all | <routine> ...) | --check' );
	process.exit( 2 );
}

const counts = { migrated: 0, none: 0 };
const skipped = [];
for ( const m of modules() ) {
	if ( !ALL && !only.has( m.routine ) ) {
		continue;
	}
	let r;
	try {
		r = migrate( m );
	} catch ( e ) {
		if ( !e.skip ) {
			throw e;
		}
		skipped.push( `${m.pkg}/${m.routine}: ${e.message}` );
		continue;
	}
	if ( !r ) {
		counts.none += 1;
		continue;
	}
	if ( !DRY ) {
		fs.writeFileSync( m.out, r.helper );
		fs.writeFileSync( m.file, r.wrapper );
	}
	counts.migrated += 1;
}
console.log( `${DRY ? 'would migrate' : 'migrated'}: ${counts.migrated}; no null branch: ${counts.none}; skipped: ${skipped.length}` );
for ( const s of skipped ) {
	console.log( `  skipped ${s}` );
}
process.exitCode = skipped.length ? 1 : 0;
