#!/usr/bin/env node
/**
* Removes per-call `new Complex128( re, im )` from base.js functions (ticket 0171):
*
*   1. A direct argument of an imported routine:     zscal( n, new Complex128( a, b ), ... );
*        -> SCALAR.re = a; SCALAR.im = b; zscal( n, SCALAR, ... );           (SCALAR2, ... for a second argument)
*   2. A variable only ever set to new Complex128( a, b ) and only read as an argument of imported routines or
*      through real()/imag()/.re/.im:                negTau = new Complex128( -tr, -ti ); ... zaxpy( n, negTau, ... );
*        -> NEG_TAU.re = -tr; NEG_TAU.im = -ti; ... zaxpy( n, NEG_TAU, ... );
*      Skipped in a module whose functions call the module's routine (self-recursion could overwrite it while live).
*   3. A constant built inside a function from literals (const CONE = new Complex128( 1.0, 0.0 )) moves to module level.
*
* The module-level objects are plain { re, im }: every routine taking a Complex128 only reads .re/.im (or passes it
* on), and no routine can call back into a module that calls it (bin/check-complex-scalars.mjs checks both), so an
* object is only ever read by the calls its module makes after setting it.
*
*   node bin/codemod-complex-scalars.mjs [--write] [--list-skipped] [files...]
*/
import fs from 'node:fs';
import { parse } from 'acorn';
import * as walk from 'acorn-walk';

const argv = process.argv.slice( 2 );
const write = argv.includes( '--write' );
let files = argv.filter( ( x ) => !x.startsWith( '--' ) );
if ( !files.length ) files = fs.globSync( 'lib/*/*/lib/base.js' );
const PURE = /^(mixed\.\w+|Math\.\w+|real|imag|hypot|copysign|fastMax|maxnum|minnum)$/;
let numConsts = new Set(); // module-level `const X = <number>` names of the current file
const isConstArg = ( a ) => a.type === 'Literal' || ( a.type === 'Identifier' && numConsts.has( a.name ) ) || ( a.type === 'UnaryExpression' && a.operator === '-' && isConstArg( a.argument ) );
const upper = ( v ) => v.replace( /([a-z0-9])([A-Z])/g, '$1_$2' ).toUpperCase();
let nDirect = 0, nStored = 0, nConst = 0;
const skipped = [];

for ( const f of files ) {
	let src = fs.readFileSync( f, 'utf8' );
	if ( !src.includes( 'new Complex128(' ) ) continue;
	const routine = f.split( '/' )[ 2 ];
	const ast = parse( src, { ecmaVersion: 'latest', sourceType: 'module', locations: true } );
	const where = ( n ) => routine + ':' + n.loc.start.line;
	numConsts = new Set( ast.body.filter( ( b ) => b.type === 'VariableDeclaration' && b.kind === 'const' ).flatMap( ( b ) => b.declarations ).filter( ( d ) => d.init && d.init.type === 'Literal' && typeof d.init.value === 'number' ).map( ( d ) => d.id.name ) );
	const libImports = new Set();
	for ( const n of ast.body ) if ( n.type === 'ImportDeclaration' && /\/[^/]+\/lib\/base\.js$/.test( n.source.value ) ) for ( const s of n.specifiers ) libImports.add( s.local.name );
	const idents = new Set(); walk.simple( ast, { Identifier( n ) { idents.add( n.name ); } } );
	let selfRecursive = false;
	walk.simple( ast, { CallExpression( c ) { if ( c.callee.name === routine ) selfRecursive = true; } } );
	const edits = [];
	const decls = []; // module-level declarations to add
	const handled = new Set();
	const pureArgs = ( args ) => { let ok = true; for ( const a of args ) walk.simple( a, { CallExpression( c ) { const nm = c.callee.type === 'MemberExpression' ? c.callee.object.name + '.' + c.callee.property.name : c.callee.name; if ( !PURE.test( nm ) ) ok = false; } } ); return ok; };
	const inBlock = ( b ) => b && /^(BlockStatement|SwitchCase)$/.test( b.type );
	const fieldSets = ( name, n, indent ) => `${name}.re = ${src.slice( n.arguments[ 0 ].start, n.arguments[ 0 ].end )};\n${indent}${name}.im = ${src.slice( n.arguments[ 1 ].start, n.arguments[ 1 ].end )};`;
	const indentOf = ( node ) => src.slice( src.lastIndexOf( '\n', node.start ) + 1, node.start );

	// 3. constants inside functions
	walk.fullAncestor( ast, ( n, anc ) => {
		if ( n.type !== 'NewExpression' || n.callee.name !== 'Complex128' || !anc.some( ( a ) => /Function/.test( a.type ) ) ) return;
		const p = anc[ anc.length - 2 ], d = anc[ anc.length - 3 ];
		if ( p.type !== 'VariableDeclarator' || p.init !== n || d.kind !== 'const' || d.declarations.length !== 1 || !n.arguments.every( isConstArg ) ) return;
		const name = p.id.name;
		if ( ast.body.some( ( b ) => b.type === 'VariableDeclaration' && b.declarations.some( ( x ) => x.id.name === name ) ) ) { skipped.push( where( n ) + ' constant ' + name + ' clashes with a module-level name' ); return; }
		const line = src.slice( src.lastIndexOf( '\n', d.start ) + 1, src.indexOf( '\n', d.end ) );
		edits.push( { s: src.lastIndexOf( '\n', d.start ), e: src.indexOf( '\n', d.end ), t: '' } );
		decls.push( line.trim() );
		handled.add( n ); nConst++;
	} );

	// 2. stored scalars, per function
	const fns = []; walk.full( ast, ( n ) => { if ( /^Function(Declaration|Expression)$|^ArrowFunctionExpression$/.test( n.type ) ) fns.push( n ); } );
	for ( const fn of fns ) {
		const refs = new Map();
		walk.fullAncestor( fn.body, ( n, anc ) => {
			if ( n.type !== 'Identifier' ) return;
			if ( [ ...anc ].slice( 0, -1 ).some( ( a ) => a !== fn && fns.includes( a ) ) ) return; // nested function
			if ( !refs.has( n.name ) ) refs.set( n.name, [] );
			refs.get( n.name ).push( anc.slice() );
		} );
		for ( const [ v, list ] of refs ) {
			const setsNew = ( anc ) => { const id = anc[ anc.length - 1 ], p = anc[ anc.length - 2 ]; const init = p.type === 'AssignmentExpression' && p.left === id ? p.right : p.type === 'VariableDeclarator' && p.id === id ? p.init : null; return init && init.type === 'NewExpression' && init.callee.name === 'Complex128' && !handled.has( init ); };
			if ( !list.some( setsNew ) ) continue;
			const plan = []; let why = null;
			for ( const anc of list ) {
				const id = anc[ anc.length - 1 ], p = anc[ anc.length - 2 ], s = anc[ anc.length - 3 ], blk = anc[ anc.length - 4 ];
				if ( p.type === 'AssignmentExpression' && p.left === id ) {
					if ( p.right.type === 'NewExpression' && p.right.callee.name === 'Complex128' && p.right.arguments.length === 2 && s.type === 'ExpressionStatement' && inBlock( blk ) ) { plan.push( { k: 'set', stmt: s, n: p.right } ); continue; }
					why = 'assigned something other than new Complex128 in a statement'; break;
				}
				if ( p.type === 'VariableDeclarator' && p.id === id ) {
					if ( !p.init ) { plan.push( { k: 'decl', d: s, node: p } ); continue; }
					if ( p.init.type === 'NewExpression' && p.init.callee.name === 'Complex128' && p.init.arguments.length === 2 && s.declarations.length === 1 && inBlock( blk ) ) { plan.push( { k: 'set', stmt: s, n: p.init } ); continue; }
					why = 'declared with another initializer'; break;
				}
				if ( p.type === 'CallExpression' && p.arguments.includes( id ) && ( libImports.has( p.callee.name ) || /^(real|imag)$/.test( p.callee.name ) ) ) { plan.push( { k: 'use', id } ); continue; }
				if ( p.type === 'MemberExpression' && p.object === id && !p.computed && /^(re|im)$/.test( p.property.name ) ) { plan.push( { k: 'use', id } ); continue; }
				why = 'used as ' + p.type + ( p.type === 'CallExpression' ? ' arg of ' + ( p.callee.name || p.callee.property?.name ) : '' ); break;
			}
			if ( !why && selfRecursive ) why = 'module calls itself';
			if ( !why && !plan.every( ( x ) => x.k !== 'set' || pureArgs( x.n.arguments ) ) ) why = 'value expression makes a call';
			let name = upper( v );
			if ( !why && ( idents.has( name ) || decls.some( ( d ) => d.includes( 'const ' + name + ' ' ) ) ) ) name = upper( v ) + '_' + upper( fn.id ? fn.id.name : 'FN' );
			if ( !why && idents.has( name ) ) why = 'name clash';
			if ( why ) { skipped.push( routine + ' ' + v + ': ' + why ); continue; }
			for ( const x of plan ) {
				if ( x.k === 'use' ) edits.push( { s: x.id.start, e: x.id.end, t: name } );
				else if ( x.k === 'set' ) { edits.push( { s: x.stmt.start, e: x.stmt.end, t: fieldSets( name, x.n, indentOf( x.stmt ) ) } ); handled.add( x.n ); }
				else { const d = x.d; if ( d.declarations.length === 1 ) edits.push( { s: src.lastIndexOf( '\n', d.start ), e: d.end, t: '' } ); else { const i = d.declarations.indexOf( x.node ); const nx = d.declarations[ i + 1 ], pv = d.declarations[ i - 1 ]; edits.push( nx ? { s: x.node.start, e: nx.start, t: '' } : { s: pv.end, e: x.node.end, t: '' } ); } }
			}
			decls.push( `const ${name} = { 're': 0.0, 'im': 0.0 }; // ${v}` );
			nStored++;
		}
	}

	// 1. direct arguments
	const perStmt = new Map();
	walk.fullAncestor( ast, ( n, anc ) => {
		if ( n.type !== 'NewExpression' || n.callee.name !== 'Complex128' || handled.has( n ) || !anc.some( ( a ) => /Function/.test( a.type ) ) ) return;
		const call = anc[ anc.length - 2 ], stmt = anc[ anc.length - 3 ], blk = anc[ anc.length - 4 ];
		const why = ( r ) => skipped.push( where( n ) + ' ' + r );
		if ( call.type !== 'CallExpression' || !call.arguments.includes( n ) ) return why( 'not a call argument (' + call.type + ')' );
		if ( !libImports.has( call.callee.name ) ) return why( 'argument of ' + ( call.callee.name || call.callee.property?.name ) + ', not an imported routine' );
		if ( stmt.type !== 'ExpressionStatement' || stmt.expression !== call || !inBlock( blk ) ) return why( 'call is not a whole statement in a block' );
		if ( !pureArgs( call.arguments ) || n.arguments.length !== 2 ) return why( 'argument makes a call' );
		if ( !perStmt.has( stmt ) ) perStmt.set( stmt, [] );
		perStmt.get( stmt ).push( n );
	} );
	let maxK = 0;
	for ( const [ stmt, nodes ] of perStmt ) {
		const indent = indentOf( stmt ); let pre = '';
		nodes.forEach( ( n, k ) => { const name = 'SCALAR' + ( k ? k + 1 : '' ); maxK = Math.max( maxK, k + 1 ); pre += fieldSets( name, n, indent ) + '\n' + indent; edits.push( { s: n.start, e: n.end, t: name } ); } );
		edits.push( { s: stmt.start, e: stmt.start, t: pre } );
		nDirect += nodes.length;
	}
	if ( maxK && ( idents.has( 'SCALAR' ) || idents.has( 'SCALAR2' ) ) ) { skipped.push( routine + ': SCALAR already defined; file not written' ); continue; }
	for ( let k = maxK; k >= 1; k-- ) decls.unshift( `const SCALAR${k > 1 ? k : ''} = { 're': 0.0, 'im': 0.0 };` );
	if ( !edits.length ) continue;
	edits.sort( ( a, b ) => b.s - a.s || b.e - a.e );
	for ( const e of edits ) src = src.slice( 0, e.s ) + e.t + src.slice( e.e );
	const consts = decls.filter( ( d ) => !/'re': 0\.0/.test( d ) ), objs = decls.filter( ( d ) => /'re': 0\.0/.test( d ) );
	let block = '';
	if ( objs.length ) block += '// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)\n' + objs.join( '\n' ) + '\n';
	// hoisted constants go at the end of VARIABLES: they may use the module's numeric constants (ONE, ZERO)
	if ( consts.length ) { const v = src.indexOf( '// VARIABLES //\n' ); const next = v < 0 ? -1 : src.slice( v + 16 ).search( /\n\n\/\/ [A-Z]+ \/\/\n/ ); if ( v < 0 || next < 0 ) { skipped.push( routine + ': no VARIABLES section for hoisted constants; file not written' ); continue; } const at = v + 16 + next; src = src.slice( 0, at ) + '\n' + consts.join( '\n' ) + '\n' + src.slice( at ); }
	if ( !block ) { /* constants only */ } else if ( src.includes( '// VARIABLES //\n' ) ) src = src.replace( '// VARIABLES //\n', '// VARIABLES //\n\n' + block );
	else if ( src.includes( '\n// MAIN //\n' ) ) src = src.replace( '\n// MAIN //\n', '\n// VARIABLES //\n\n' + block + '\n\n// MAIN //\n' );
	else { const imps = [ ...src.matchAll( /^import .*;$/gm ) ]; const at = imps.length ? imps[ imps.length - 1 ].index + imps[ imps.length - 1 ][ 0 ].length + 1 : 0; src = src.slice( 0, at ) + '\n\n// VARIABLES //\n\n' + block + src.slice( at ); }
	const code = src.replace( /^import .*$/gm, '' ).replace( /\/\*[\s\S]*?\*\//g, '' ).replace( /\/\/.*$/gm, '' ).replace( /'[^'\n]*'/g, '' );
	if ( !/\bComplex128\b/.test( code ) ) src = src.replace( /^import Complex128 from .*\n/m, '' );
	if ( write ) fs.writeFileSync( f, src );
}
console.log( `direct arguments ${nDirect}, stored scalars ${nStored}, hoisted constants ${nConst}` + ( write ? '' : ' (dry run)' ) );
const reasons = {}; for ( const s of skipped ) { const r = s.replace( /^\S+( \w+)?:? /, '' ).replace( /\(.*\)|arg of \S+|argument of \S+/, '…' ); reasons[ r ] = ( reasons[ r ] || 0 ) + 1; }
console.log( 'skipped', skipped.length, reasons );
if ( argv.includes( '--list-skipped' ) ) skipped.forEach( ( s ) => console.log( '  ' + s ) );
