//! Abstract Syntax Tree (AST) and deterministic round-trip formatter for Verilog-A source files.

use std::fmt::Write;

use crate::span::Span;

/// Top-level parsed Verilog-A translation unit.
#[derive(Clone, Debug, PartialEq)]
pub struct SourceFile {
    /// Sequence of top-level `nature`, `discipline`, and `module` declarations.
    pub items: Vec<TopItem>,
}

/// A top-level Verilog-A declaration.
#[derive(Clone, Debug, PartialEq)]
pub enum TopItem {
    /// `nature ... endnature`
    Nature(NatureDecl),
    /// `discipline ... enddiscipline`
    Discipline(DisciplineDecl),
    /// `module ... endmodule`
    Module(ModuleDecl),
}

/// Verilog-A `nature` declaration (e.g. `Voltage`, `Current`, `Temperature`, `Power`).
#[derive(Clone, Debug, PartialEq)]
pub struct NatureDecl {
    /// Nature identifier.
    pub name: String,
    /// Optional parent nature (`nature Sub : Parent;`).
    pub parent: Option<String>,
    /// Key-value attributes (`units`, `access`, `abstol`, `ddt_nature`, `idt_nature`, ...).
    pub attributes: Vec<(String, Expr)>,
    /// Full source span.
    pub span: Span,
}

/// Verilog-A `discipline` declaration (e.g. `electrical`, `thermal`).
#[derive(Clone, Debug, PartialEq)]
pub struct DisciplineDecl {
    /// Discipline identifier.
    pub name: String,
    /// Optional domain (`continuous` or `discrete`).
    pub domain: Option<String>,
    /// Potential nature name (`potential Voltage;`).
    pub potential: Option<String>,
    /// Flow nature name (`flow Current;`).
    pub flow: Option<String>,
    /// Full source span.
    pub span: Span,
}

/// Metadata attribute entry inside `(* name = value, ... *)`.
#[derive(Clone, Debug, PartialEq)]
pub struct Attribute {
    /// Attribute key (e.g. `"desc"`, `"units"`, `"type"`).
    pub name: String,
    /// Optional attribute value expression.
    pub value: Option<Expr>,
    /// Source span of the attribute item.
    pub span: Span,
}

/// Direction of a module port.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PortDirection {
    /// `input`
    Input,
    /// `output`
    Output,
    /// `inout`
    Inout,
}

/// Module port direction declaration (`inout d, g, s, b;` or `inout electrical p, n;`).
#[derive(Clone, Debug, PartialEq)]
pub struct PortDecl {
    /// Port direction.
    pub direction: PortDirection,
    /// Optional inline discipline name.
    pub discipline: Option<String>,
    /// Declared port names.
    pub names: Vec<String>,
    /// Full source span.
    pub span: Span,
}

/// Net / node discipline declaration (`electrical d, g, s, b;`, `thermal t;`, `ground gnd;`).
#[derive(Clone, Debug, PartialEq)]
pub struct NetDecl {
    /// Discipline name (`"electrical"`, `"thermal"`, `"ground"`, ...).
    pub discipline: String,
    /// True when declared via `ground ...;`.
    pub is_ground: bool,
    /// Declared net/node names.
    pub names: Vec<String>,
    /// Full source span.
    pub span: Span,
}

/// Named branch declaration (`branch (p, n) br;` or `branch (p) br;`).
#[derive(Clone, Debug, PartialEq)]
pub struct BranchDecl {
    /// Branch identifier.
    pub name: String,
    /// Positive node name.
    pub pos: String,
    /// Optional negative node name (`None` means reference/ground).
    pub neg: Option<String>,
    /// Full source span.
    pub span: Span,
}

/// Parameter value type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ParamType {
    /// `real`
    Real,
    /// `integer`
    Integer,
    /// `string`
    String,
}

/// Parameter range constraint polarity (`from` vs `exclude`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BoundKind {
    /// Allowed interval (`from [a:b)`).
    From,
    /// Excluded interval or single value (`exclude 0`, `exclude [a:b]`).
    Exclude,
}

/// Endpoint of a Verilog-A parameter range bound.
#[derive(Clone, Debug, PartialEq)]
pub enum RangeEndpoint {
    /// Finite expression bound.
    Finite(Expr),
    /// `-inf`
    NegInf,
    /// `+inf` / `inf`
    PosInf,
}

/// A `from` or `exclude` parameter bound clause.
#[derive(Clone, Debug, PartialEq)]
pub struct RangeBound {
    /// `from` or `exclude`.
    pub kind: BoundKind,
    /// Lower endpoint (or the single excluded value when `is_single` is true).
    pub lower: RangeEndpoint,
    /// True if lower endpoint is closed `[` (inclusive); false if open `(`.
    pub lower_inclusive: bool,
    /// Upper endpoint (equals `lower` for single-value `exclude expr`).
    pub upper: RangeEndpoint,
    /// True if upper endpoint is closed `]` (inclusive); false if open `)`.
    pub upper_inclusive: bool,
    /// True for single-value `exclude expr` (as opposed to interval `[a:b]`).
    pub is_single: bool,
    /// Source span of the bound clause.
    pub span: Span,
}

/// Module `parameter` or `localparam` declaration.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamDecl {
    /// Attached `(* ... *)` attributes.
    pub attributes: Vec<Attribute>,
    /// Parameter type (`real`, `integer`, or `string`).
    pub ty: ParamType,
    /// True when declared via `localparam`.
    pub is_local: bool,
    /// Parameter identifier.
    pub name: String,
    /// Default value expression.
    pub default: Expr,
    /// Zero or more `from` / `exclude` range constraints.
    pub bounds: Vec<RangeBound>,
    /// Full source span.
    pub span: Span,
}

/// Parameter alias declaration (`aliasparam alias = target;`).
#[derive(Clone, Debug, PartialEq)]
pub struct AliasParamDecl {
    /// Alias parameter name.
    pub alias: String,
    /// Target parameter name.
    pub target: String,
    /// Full source span.
    pub span: Span,
}

/// Scalar local/module variable type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum VarType {
    /// `real`
    Real,
    /// `integer`
    Integer,
}

/// Single variable declarator with optional initializer (`x` or `x = 0.0`).
#[derive(Clone, Debug, PartialEq)]
pub struct VarInit {
    /// Variable identifier.
    pub name: String,
    /// Optional initializer expression.
    pub init: Option<Expr>,
    /// Source span of the declarator.
    pub span: Span,
}

/// Variable declaration statement (`real x, y = 1.0;`).
#[derive(Clone, Debug, PartialEq)]
pub struct VarDecl {
    /// Attached `(* ... *)` attributes.
    pub attributes: Vec<Attribute>,
    /// Variable type (`real` or `integer`).
    pub ty: VarType,
    /// Declared variables.
    pub decls: Vec<VarInit>,
    /// Full source span.
    pub span: Span,
}

/// Parameter of an `analog function`.
#[derive(Clone, Debug, PartialEq)]
pub struct AnalogFnParam {
    /// Direction (`input`, `output`, or `inout`).
    pub direction: PortDirection,
    /// Scalar type (`real` or `integer`).
    pub ty: VarType,
    /// Parameter name.
    pub name: String,
    /// Source span.
    pub span: Span,
}

/// `analog function ... endfunction` declaration.
#[derive(Clone, Debug, PartialEq)]
pub struct AnalogFunctionDecl {
    /// Return type (`real` or `integer`).
    pub ty: VarType,
    /// Function identifier (also acts as return-value assignee inside the body).
    pub name: String,
    /// Formal parameters in declaration order.
    pub params: Vec<AnalogFnParam>,
    /// Local variable declarations inside the function.
    pub vars: Vec<VarDecl>,
    /// Function body statement.
    pub body: Box<Stmt>,
    /// Full source span.
    pub span: Span,
}

/// Verilog-A `module ... endmodule` declaration.
#[derive(Clone, Debug, PartialEq)]
pub struct ModuleDecl {
    /// Attached `(* ... *)` attributes.
    pub attributes: Vec<Attribute>,
    /// Module identifier.
    pub name: String,
    /// Ordered external port names.
    pub ports: Vec<String>,
    /// Port direction declarations.
    pub port_decls: Vec<PortDecl>,
    /// Discipline / ground net declarations.
    pub nets: Vec<NetDecl>,
    /// Named branch declarations.
    pub branches: Vec<BranchDecl>,
    /// Parameter and localparam declarations.
    pub params: Vec<ParamDecl>,
    /// Parameter aliases (`aliasparam`).
    pub aliases: Vec<AliasParamDecl>,
    /// Module-scope variable declarations.
    pub vars: Vec<VarDecl>,
    /// `analog function` definitions.
    pub functions: Vec<AnalogFunctionDecl>,
    /// `analog` behavioral statements/blocks.
    pub analog_blocks: Vec<Stmt>,
    /// Full source span.
    pub span: Span,
}

/// Assignment operator kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AssignOp {
    /// `=`
    Assign,
    /// `+=`
    AddAssign,
    /// `-=`
    SubAssign,
    /// `*=`
    MulAssign,
    /// `/=`
    DivAssign,
}

/// Syntactic branch reference inside a contribution target (`I(p, n)`, `V(br)`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BranchAccess {
    /// First argument (positive node or named branch).
    pub pos: String,
    /// Optional second argument (negative node).
    pub neg: Option<String>,
}

/// Statement inside an `analog` block or `analog function`.
#[derive(Clone, Debug, PartialEq)]
pub enum Stmt {
    /// Sequential `begin [: label] [vars] stmts... end` block.
    Block {
        /// Optional block label (`begin : lbl`).
        label: Option<String>,
        /// Local block variable declarations.
        vars: Vec<VarDecl>,
        /// Statements in sequence.
        stmts: Vec<Stmt>,
        /// Source span.
        span: Span,
    },
    /// Variable assignment (`x = expr;`, `x += expr;`).
    Assign {
        /// Target variable name.
        target: String,
        /// Assignment operator.
        op: AssignOp,
        /// Right-hand value expression.
        value: Expr,
        /// Source span.
        span: Span,
    },
    /// Analog branch contribution (`I(p, n) <+ expr;`, `V(br) <+ expr;`).
    Contribute {
        /// Access function name (e.g. `"I"`, `"V"`, `"Pwr"`, `"Temp"`).
        nature: String,
        /// Branch or node pair targeted by the contribution.
        target: BranchAccess,
        /// Contributed expression.
        value: Expr,
        /// Source span.
        span: Span,
    },
    /// Conditional `if (cond) then_branch [else else_branch]`.
    If {
        /// Condition expression.
        cond: Expr,
        /// Branch executed when `cond` is truthy.
        then_branch: Box<Stmt>,
        /// Optional `else` branch.
        else_branch: Option<Box<Stmt>>,
        /// Source span.
        span: Span,
    },
    /// `while (cond) body` loop.
    While {
        /// Loop condition.
        cond: Expr,
        /// Loop body.
        body: Box<Stmt>,
        /// Source span.
        span: Span,
    },
    /// `for (init; cond; step) body` loop.
    For {
        /// Optional initializer statement.
        init: Option<Box<Stmt>>,
        /// Optional loop condition.
        cond: Option<Expr>,
        /// Optional step statement.
        step: Option<Box<Stmt>>,
        /// Loop body.
        body: Box<Stmt>,
        /// Source span.
        span: Span,
    },
    /// `case (expr) ... endcase` multi-way branch.
    Case {
        /// Scrutinee expression.
        expr: Expr,
        /// Non-default case arms `(patterns, body)`.
        arms: Vec<(Vec<Expr>, Stmt)>,
        /// Optional `default` arm body.
        default: Option<Box<Stmt>>,
        /// Source span.
        span: Span,
    },
    /// Standalone expression statement (e.g. `$strobe(...);`, `$bound_step(...);`).
    ExprStmt {
        /// Evaluated expression.
        expr: Expr,
        /// Source span.
        span: Span,
    },
    /// Empty statement `;`.
    Empty {
        /// Source span.
        span: Span,
    },
}

impl Stmt {
    /// Return the source [`Span`] of this statement.
    #[must_use]
    pub const fn span(&self) -> Span {
        match self {
            Self::Block { span, .. }
            | Self::Assign { span, .. }
            | Self::Contribute { span, .. }
            | Self::If { span, .. }
            | Self::While { span, .. }
            | Self::For { span, .. }
            | Self::Case { span, .. }
            | Self::ExprStmt { span, .. }
            | Self::Empty { span } => *span,
        }
    }
}

/// Unary prefix operator.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UnaryOp {
    /// `+x`
    Pos,
    /// `-x`
    Neg,
    /// `!x`
    Not,
    /// `~x`
    BitNot,
}

/// Binary infix operator.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinaryOp {
    /// `+`
    Add,
    /// `-`
    Sub,
    /// `*`
    Mul,
    /// `/`
    Div,
    /// `%`
    Rem,
    /// `**`
    Pow,
    /// `==`
    Eq,
    /// `!=`
    Ne,
    /// `<`
    Lt,
    /// `<=`
    Le,
    /// `>`
    Gt,
    /// `>=`
    Ge,
    /// `&&`
    And,
    /// `||`
    Or,
    /// `&`
    BitAnd,
    /// `|`
    BitOr,
    /// `^`
    BitXor,
    /// `<<`
    Shl,
    /// `>>`
    Shr,
}

/// Spanned expression node.
#[derive(Clone, Debug, PartialEq)]
pub struct Expr {
    /// Expression payload.
    pub kind: ExprKind,
    /// Source span.
    pub span: Span,
}

impl Expr {
    /// Construct a new [`Expr`].
    #[must_use]
    pub const fn new(kind: ExprKind, span: Span) -> Self {
        Self { kind, span }
    }
}

/// Expression variants in Verilog-A.
#[derive(Clone, Debug, PartialEq)]
pub enum ExprKind {
    /// Floating-point literal.
    Real(f64),
    /// Integer literal.
    Int(i64),
    /// String literal.
    Str(String),
    /// Symbolic infinity `inf`.
    Inf,
    /// Identifier reference (variable, parameter, node, branch).
    Ident(String),
    /// Unary prefix operation.
    Unary {
        /// Operator.
        op: UnaryOp,
        /// Operand.
        expr: Box<Expr>,
    },
    /// Binary infix operation.
    Binary {
        /// Operator.
        op: BinaryOp,
        /// Left operand.
        lhs: Box<Expr>,
        /// Right operand.
        rhs: Box<Expr>,
    },
    /// Conditional ternary expression `cond ? then_expr : else_expr`.
    Ternary {
        /// Condition.
        cond: Box<Expr>,
        /// Value when condition is truthy.
        then_expr: Box<Expr>,
        /// Value when condition is falsy.
        else_expr: Box<Expr>,
    },
    /// Function or analog operator call (`V(a, b)`, `I(br)`, `ddt(q)`, `limexp(x)`,
    /// `white_noise(...)`, `flicker_noise(...)`, `analysis("dc")`, user `analog function`).
    Call {
        /// Callee identifier.
        callee: String,
        /// Argument expressions.
        args: Vec<Expr>,
    },
    /// System function call (`$temperature`, `$vt`, `$vt(T)`, `$mfactor`, `$limit(...)`,
    /// `$param_given(...)`, `$abstime`).
    SysCall {
        /// System function name without leading `$`.
        name: String,
        /// Argument expressions (empty for `$temperature`, `$mfactor`, `$abstime`, bare `$vt`).
        args: Vec<Expr>,
    },
}

/// Format a parsed [`SourceFile`] back into canonical Verilog-A source text for round-trip
/// verification and debugging.
#[must_use]
pub fn format_source_file(file: &SourceFile) -> String {
    let mut out = String::new();
    for (idx, item) in file.items.iter().enumerate() {
        if idx > 0 {
            out.push('\n');
        }
        match item {
            TopItem::Nature(n) => fmt_nature(n, &mut out),
            TopItem::Discipline(d) => fmt_discipline(d, &mut out),
            TopItem::Module(m) => fmt_module(m, &mut out),
        }
    }
    out
}

fn fmt_attrs(attrs: &[Attribute], out: &mut String) {
    if attrs.is_empty() {
        return;
    }
    out.push_str("(* ");
    for (i, a) in attrs.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&a.name);
        if let Some(val) = &a.value {
            out.push_str(" = ");
            fmt_expr(val, out);
        }
    }
    out.push_str(" *) ");
}

fn fmt_nature(n: &NatureDecl, out: &mut String) {
    let _ = write!(out, "nature {}", n.name);
    if let Some(parent) = &n.parent {
        let _ = write!(out, " : {parent}");
    }
    out.push_str(";\n");
    for (k, v) in &n.attributes {
        let _ = write!(out, "  {k} = ");
        fmt_expr(v, out);
        out.push_str(";\n");
    }
    out.push_str("endnature\n");
}

fn fmt_discipline(d: &DisciplineDecl, out: &mut String) {
    let _ = writeln!(out, "discipline {};", d.name);
    if let Some(dom) = &d.domain {
        let _ = writeln!(out, "  domain {dom};");
    }
    if let Some(pot) = &d.potential {
        let _ = writeln!(out, "  potential {pot};");
    }
    if let Some(flow) = &d.flow {
        let _ = writeln!(out, "  flow {flow};");
    }
    out.push_str("enddiscipline\n");
}

fn fmt_module(m: &ModuleDecl, out: &mut String) {
    fmt_attrs(&m.attributes, out);
    let _ = writeln!(out, "module {}({});", m.name, m.ports.join(", "));
    for p in &m.port_decls {
        let dir = match p.direction {
            PortDirection::Input => "input",
            PortDirection::Output => "output",
            PortDirection::Inout => "inout",
        };
        if let Some(disc) = &p.discipline {
            let _ = writeln!(out, "  {dir} {disc} {};", p.names.join(", "));
        } else {
            let _ = writeln!(out, "  {dir} {};", p.names.join(", "));
        }
    }
    for net in &m.nets {
        if net.is_ground {
            let _ = writeln!(out, "  ground {};", net.names.join(", "));
        } else {
            let _ = writeln!(out, "  {} {};", net.discipline, net.names.join(", "));
        }
    }
    for b in &m.branches {
        if let Some(neg) = &b.neg {
            let _ = writeln!(out, "  branch ({}, {}) {};", b.pos, neg, b.name);
        } else {
            let _ = writeln!(out, "  branch ({}) {};", b.pos, b.name);
        }
    }
    for p in &m.params {
        out.push_str("  ");
        fmt_attrs(&p.attributes, out);
        let kw = if p.is_local {
            "localparam"
        } else {
            "parameter"
        };
        let ty = match p.ty {
            ParamType::Real => "real",
            ParamType::Integer => "integer",
            ParamType::String => "string",
        };
        let _ = write!(out, "{kw} {ty} {} = ", p.name);
        fmt_expr(&p.default, out);
        for bound in &p.bounds {
            let bkw = match bound.kind {
                BoundKind::From => "from",
                BoundKind::Exclude => "exclude",
            };
            let _ = write!(out, " {bkw} ");
            if bound.is_single {
                fmt_endpoint(&bound.lower, out);
            } else {
                out.push(if bound.lower_inclusive { '[' } else { '(' });
                fmt_endpoint(&bound.lower, out);
                out.push(':');
                fmt_endpoint(&bound.upper, out);
                out.push(if bound.upper_inclusive { ']' } else { ')' });
            }
        }
        out.push_str(";\n");
    }
    for a in &m.aliases {
        let _ = writeln!(out, "  aliasparam {} = {};", a.alias, a.target);
    }
    for v in &m.vars {
        fmt_var_decl(v, 2, out);
    }
    for f in &m.functions {
        let ty = match f.ty {
            VarType::Real => "real",
            VarType::Integer => "integer",
        };
        let _ = writeln!(out, "  analog function {ty} {};", f.name);
        for p in &f.params {
            let dir = match p.direction {
                PortDirection::Input => "input",
                PortDirection::Output => "output",
                PortDirection::Inout => "inout",
            };
            let pty = match p.ty {
                VarType::Real => "real",
                VarType::Integer => "integer",
            };
            let _ = writeln!(out, "    {dir} {};", p.name);
            let _ = writeln!(out, "    {pty} {};", p.name);
        }
        for v in &f.vars {
            fmt_var_decl(v, 4, out);
        }
        fmt_stmt(&f.body, 4, out);
        out.push_str("  endfunction\n");
    }
    for block in &m.analog_blocks {
        out.push_str("  analog ");
        fmt_stmt(block, 2, out);
    }
    out.push_str("endmodule\n");
}

fn fmt_endpoint(ep: &RangeEndpoint, out: &mut String) {
    match ep {
        RangeEndpoint::Finite(e) => fmt_expr(e, out),
        RangeEndpoint::NegInf => out.push_str("-inf"),
        RangeEndpoint::PosInf => out.push_str("inf"),
    }
}

fn fmt_var_decl(v: &VarDecl, indent: usize, out: &mut String) {
    for _ in 0..indent {
        out.push(' ');
    }
    fmt_attrs(&v.attributes, out);
    let ty = match v.ty {
        VarType::Real => "real",
        VarType::Integer => "integer",
    };
    let _ = write!(out, "{ty} ");
    for (i, d) in v.decls.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&d.name);
        if let Some(init) = &d.init {
            out.push_str(" = ");
            fmt_expr(init, out);
        }
    }
    out.push_str(";\n");
}

fn fmt_stmt(stmt: &Stmt, indent: usize, out: &mut String) {
    let pad = " ".repeat(indent);
    match stmt {
        Stmt::Block {
            label, vars, stmts, ..
        } => {
            out.push_str("begin");
            if let Some(lbl) = label {
                let _ = write!(out, " : {lbl}");
            }
            out.push('\n');
            for v in vars {
                fmt_var_decl(v, indent + 2, out);
            }
            for s in stmts {
                out.push_str(&" ".repeat(indent + 2));
                fmt_stmt(s, indent + 2, out);
            }
            let _ = writeln!(out, "{pad}end");
        }
        Stmt::Assign {
            target, op, value, ..
        } => {
            let op_s = match op {
                AssignOp::Assign => "=",
                AssignOp::AddAssign => "+=",
                AssignOp::SubAssign => "-=",
                AssignOp::MulAssign => "*=",
                AssignOp::DivAssign => "/=",
            };
            let _ = write!(out, "{target} {op_s} ");
            fmt_expr(value, out);
            out.push_str(";\n");
        }
        Stmt::Contribute {
            nature,
            target,
            value,
            ..
        } => {
            if let Some(neg) = &target.neg {
                let _ = write!(out, "{nature}({}, {neg}) <+ ", target.pos);
            } else {
                let _ = write!(out, "{nature}({}) <+ ", target.pos);
            }
            fmt_expr(value, out);
            out.push_str(";\n");
        }
        Stmt::If {
            cond,
            then_branch,
            else_branch,
            ..
        } => {
            out.push_str("if (");
            fmt_expr(cond, out);
            out.push_str(") ");
            fmt_stmt(then_branch, indent, out);
            if let Some(eb) = else_branch {
                let _ = write!(out, "{pad}else ");
                fmt_stmt(eb, indent, out);
            }
        }
        Stmt::While { cond, body, .. } => {
            out.push_str("while (");
            fmt_expr(cond, out);
            out.push_str(") ");
            fmt_stmt(body, indent, out);
        }
        Stmt::For {
            init,
            cond,
            step,
            body,
            ..
        } => {
            out.push_str("for (");
            if let Some(i) = init {
                fmt_stmt_inline(i, out);
            }
            out.push_str("; ");
            if let Some(c) = cond {
                fmt_expr(c, out);
            }
            out.push_str("; ");
            if let Some(s) = step {
                fmt_stmt_inline(s, out);
            }
            out.push_str(") ");
            fmt_stmt(body, indent, out);
        }
        Stmt::Case {
            expr,
            arms,
            default,
            ..
        } => {
            out.push_str("case (");
            fmt_expr(expr, out);
            out.push_str(")\n");
            for (pats, body) in arms {
                out.push_str(&" ".repeat(indent + 2));
                for (i, p) in pats.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    fmt_expr(p, out);
                }
                out.push_str(": ");
                fmt_stmt(body, indent + 2, out);
            }
            if let Some(def) = default {
                let _ = write!(out, "{}default: ", " ".repeat(indent + 2));
                fmt_stmt(def, indent + 2, out);
            }
            let _ = writeln!(out, "{pad}endcase");
        }
        Stmt::ExprStmt { expr, .. } => {
            fmt_expr(expr, out);
            out.push_str(";\n");
        }
        Stmt::Empty { .. } => {
            out.push_str(";\n");
        }
    }
}

fn fmt_stmt_inline(stmt: &Stmt, out: &mut String) {
    match stmt {
        Stmt::Assign {
            target, op, value, ..
        } => {
            let op_s = match op {
                AssignOp::Assign => "=",
                AssignOp::AddAssign => "+=",
                AssignOp::SubAssign => "-=",
                AssignOp::MulAssign => "*=",
                AssignOp::DivAssign => "/=",
            };
            let _ = write!(out, "{target} {op_s} ");
            fmt_expr(value, out);
        }
        Stmt::Contribute {
            nature,
            target,
            value,
            ..
        } => {
            if let Some(neg) = &target.neg {
                let _ = write!(out, "{nature}({}, {neg}) <+ ", target.pos);
            } else {
                let _ = write!(out, "{nature}({}) <+ ", target.pos);
            }
            fmt_expr(value, out);
        }
        Stmt::ExprStmt { expr, .. } => {
            fmt_expr(expr, out);
        }
        _ => {}
    }
}

fn fmt_expr(expr: &Expr, out: &mut String) {
    match &expr.kind {
        ExprKind::Real(v) => {
            if v.fract() == 0.0 && v.abs() < 1e15 {
                let _ = write!(out, "{v:.1}");
            } else {
                let _ = write!(out, "{v:e}");
            }
        }
        ExprKind::Int(i) => {
            let _ = write!(out, "{i}");
        }
        ExprKind::Str(s) => {
            out.push('"');
            for ch in s.chars() {
                match ch {
                    '"' => out.push_str("\\\""),
                    '\\' => out.push_str("\\\\"),
                    '\n' => out.push_str("\\n"),
                    '\t' => out.push_str("\\t"),
                    '\r' => out.push_str("\\r"),
                    other => out.push(other),
                }
            }
            out.push('"');
        }
        ExprKind::Inf => out.push_str("inf"),
        ExprKind::Ident(s) => out.push_str(s),
        ExprKind::Unary { op, expr } => {
            let s = match op {
                UnaryOp::Pos => "+",
                UnaryOp::Neg => "-",
                UnaryOp::Not => "!",
                UnaryOp::BitNot => "~",
            };
            out.push('(');
            out.push_str(s);
            fmt_expr(expr, out);
            out.push(')');
        }
        ExprKind::Binary { op, lhs, rhs } => {
            let s = match op {
                BinaryOp::Add => "+",
                BinaryOp::Sub => "-",
                BinaryOp::Mul => "*",
                BinaryOp::Div => "/",
                BinaryOp::Rem => "%",
                BinaryOp::Pow => "**",
                BinaryOp::Eq => "==",
                BinaryOp::Ne => "!=",
                BinaryOp::Lt => "<",
                BinaryOp::Le => "<=",
                BinaryOp::Gt => ">",
                BinaryOp::Ge => ">=",
                BinaryOp::And => "&&",
                BinaryOp::Or => "||",
                BinaryOp::BitAnd => "&",
                BinaryOp::BitOr => "|",
                BinaryOp::BitXor => "^",
                BinaryOp::Shl => "<<",
                BinaryOp::Shr => ">>",
            };
            out.push('(');
            fmt_expr(lhs, out);
            let _ = write!(out, " {s} ");
            fmt_expr(rhs, out);
            out.push(')');
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            out.push('(');
            fmt_expr(cond, out);
            out.push_str(" ? ");
            fmt_expr(then_expr, out);
            out.push_str(" : ");
            fmt_expr(else_expr, out);
            out.push(')');
        }
        ExprKind::Call { callee, args } => {
            let _ = write!(out, "{callee}(");
            for (i, a) in args.iter().enumerate() {
                if i > 0 {
                    out.push_str(", ");
                }
                fmt_expr(a, out);
            }
            out.push(')');
        }
        ExprKind::SysCall { name, args } => {
            let _ = write!(out, "${name}");
            if !args.is_empty() {
                out.push('(');
                for (i, a) in args.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    fmt_expr(a, out);
                }
                out.push(')');
            }
        }
    }
}
