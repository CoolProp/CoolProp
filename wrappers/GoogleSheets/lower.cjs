// Rewrites the ES2020+ syntax Emscripten emits (??=, ||=, &&=, class fields, ?., ??, BigInt
// literals) to ES2019, in place, because the Apps Script editor's parser rejects it. Then
// re-parses the result as ES2019 so any construct this script does not handle fails loudly
// here, not in the editor. BigInt literals become BigInt() calls, which still need a runtime
// with BigInt.
//
// Usage: NODE_PATH=<emsdk>/upstream/emscripten/node_modules node lower.cjs <file.js>
const fs = require('fs');
const acorn = require('acorn');

/**
 * Collects every AST node of the given type, depth first.
 * @param {Object} node Root acorn node.
 * @param {string} type Node type to collect.
 * @param {Array<Object>} found Accumulator.
 * @return {Array<Object>} The accumulator.
 */
function collect(node, type, found) {
  if (!node || typeof node.type !== 'string') return found;
  if (node.type === type) found.push(node);
  for (const key of Object.keys(node)) {
    const child = node[key];
    if (Array.isArray(child)) child.forEach((c) => collect(c, type, found));
    else if (child && typeof child === 'object') collect(child, type, found);
  }
  return found;
}

/**
 * Applies one rewrite and returns the new source, or null when nothing is left to rewrite.
 *
 * One rewrite per parse keeps every offset valid without tracking nested edits. The
 * innermost (last starting) node goes first so an outer rewrite copies already-lowered text.
 * `L op= R` becomes `L op (L = R)`; L is evaluated twice, which is safe for the plain
 * identifiers and member chains Emscripten emits.
 *
 * @param {string} src Current source text.
 * @return {?string} Rewritten source, or null.
 */
function lowerOnce(src) {
  // preserveParens keeps parentheses inside node ranges, so copied operands keep their grouping.
  const ast = acorn.parse(src, { ecmaVersion: 'latest', preserveParens: true });
  const text = (n) => src.slice(n.start, n.end);
  const logical = collect(ast, 'AssignmentExpression', [])
    .filter((n) => ['??=', '||=', '&&='].includes(n.operator))
    .sort((a, b) => b.start - a.start)[0];
  if (logical) {
    const left = text(logical.left), op = logical.operator.slice(0, 2);
    return src.slice(0, logical.start) + `(${left}${op}(${left}=(${text(logical.right)})))` +
      src.slice(logical.end);
  }
  const field = collect(ast, 'PropertyDefinition', [])[0];
  if (field) {
    const cls = collect(ast, 'ClassBody', []).find((c) => c.body.includes(field));
    const ctor = cls.body.find((m) => m.type === 'MethodDefinition' && m.kind === 'constructor');
    const owner = collect(ast, 'ClassDeclaration', []).concat(collect(ast, 'ClassExpression', []))
      .find((c) => c.body === cls);
    if (field.static || field.computed || owner.superClass) {
      throw new Error('class field form not handled at offset ' + field.start);
    }
    // Move the initializer into the constructor, creating one if the class has none.
    // Several fields of one class end up in reverse order, which only matters if one
    // initializer reads another; Emscripten's are all literals.
    const init = `this.${text(field.key)}=${field.value ? text(field.value) : 'void 0'};`;
    let end = field.end;
    if (src[end] === ';') end++;
    if (!ctor) return src.slice(0, field.start) + `constructor(){${init}}` + src.slice(end);
    const at = ctor.value.body.start + 1;
    if (field.start < at) return src.slice(0, field.start) + src.slice(end, at) + init + src.slice(at);
    return src.slice(0, at) + init + src.slice(at, field.start) + src.slice(end);
  }
  // a?.b.c becomes (a==null?void 0:a.b.c). Only the innermost optional link of a chain is
  // rewritten per pass; later links stay inside the else branch for the next pass. The
  // object text is duplicated, which is safe for the side-effect-free objects Emscripten emits.
  const chain = collect(ast, 'ChainExpression', []).sort((a, b) => b.start - a.start)[0];
  if (chain) {
    let link = null;
    for (let n = chain.expression; n; n = n.object || n.callee) if (n.optional) link = n;
    const object = link.object || link.callee;
    const dot = src.indexOf('?.', object.end);
    const plainMember = link.type === 'MemberExpression' && !link.computed;
    const rest = src.slice(chain.start, dot) + (plainMember ? '.' : '') + src.slice(dot + 2, chain.end);
    return src.slice(0, chain.start) + `((${text(object)})==null?void 0:${rest})` + src.slice(chain.end);
  }
  // a??b becomes (a!=null?a:b); innermost first so the copied left side is already lowered.
  const nullish = collect(ast, 'LogicalExpression', []).filter((n) => n.operator === '??')
    .sort((a, b) => b.start - a.start || a.end - b.end)[0];
  if (nullish) {
    const left = text(nullish.left);
    return src.slice(0, nullish.start) + `((${left})!=null?(${left}):(${text(nullish.right)}))` +
      src.slice(nullish.end);
  }
  const big = collect(ast, 'Literal', []).find((n) => n.bigint !== undefined);
  // A string, not a number literal: numbers above 2^53 would be rounded before BigInt sees them.
  if (big) return src.slice(0, big.start) + `BigInt("${big.bigint}")` + src.slice(big.end);
  return null;
}

const file = process.argv[2];
let src = fs.readFileSync(file, 'utf8'), next, count = 0;
while ((next = lowerOnce(src)) !== null) { src = next; count++; }
// Put each statement of createCoolProp on its own line, so a parse error reported by the
// Apps Script editor names a useful line instead of one 130 kB line.
const body = acorn.parse(src, { ecmaVersion: 2019 }).body[0].body.body;
for (const statement of body.slice().reverse()) {
  if (src[statement.end] !== '\n') src = src.slice(0, statement.end) + '\n' + src.slice(statement.end);
}
acorn.parse(src, { ecmaVersion: 2019 });
fs.writeFileSync(file, src);
console.log(`lowered ${count} constructs; ${file} parses as ES2019`);
