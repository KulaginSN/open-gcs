// SPDX-License-Identifier: MIT
// OGCS — Open Geometry Constraint Solver
//
// Крейт  : ogcs-serde (сквозной, уровни 3+)
// Файл   : src/dto.rs
// Назначение: DTO модели и журнала: сериализуемые данные вместо непрозрачных объектов.
// Purpose   : model and journal DTOs: serializable data instead of opaque objects.
//
// Математика: MATH.md — (формат данных; значения во внутренних единицах)
// Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
//
// Вариант (a): сохраняются данные (версия, переменные, эскизы, тела), а объекты
// сущностей и ограничений восстанавливаются по виду через фабрику. Виды, для которых
// восстановление невозможно (сущности со ссылками на другие сущности, неизвестные
// ограничения), дают типизированную ошибку, а не тихую потерю данных.
// Variant (a): the data is stored (version, variables, sketches, bodies) while entity
// and constraint objects are rebuilt by kind through a factory. Kinds that cannot be
// rebuilt (entities referencing other entities, unknown constraints) yield a typed
// error rather than silently losing data.

use serde::{Deserialize, Serialize};

use ogcs_constraints::registry::{ConstraintArgs, Registry};
use ogcs_constraints::ConstraintKind;
use ogcs_core::{DetMap, EntityId, Error, Result, VarId};
use ogcs_geometry::{Body, Entity, EntityKind};
use ogcs_model::{Journal, JournalEntry, Model, Sketch, VarStatus, Variable};

/// Статус переменной «свободна» в сериализуемой форме.
/// The "free" variable status in its serializable form.
const STATUS_FREE: u8 = 0;
/// Статус «зафиксирована». / The "fixed" status.
const STATUS_FIXED: u8 = 1;
/// Статус «ведомая». / The "driven" status.
const STATUS_DRIVEN: u8 = 2;
/// Статус «производная». / The "derived" status.
const STATUS_DERIVED: u8 = 3;

/// Переменная в DTO. / A variable in the DTO.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
struct VarDto {
    value: f64,
    status: u8,
    scale: f64,
    lo: f64,
    hi: f64,
}

/// Сущность в DTO: вид и переменные в порядке параметров.
/// An entity in the DTO: the kind and the variables in parameter order.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct EntityDto {
    kind: String,
    vars: Vec<VarDto>,
}

/// Ограничение в DTO: вид, индексы операндов, размер и цели фиксации.
/// A constraint in the DTO: the kind, operand indices, the dimension and fix targets.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct ConstraintDto {
    kind: String,
    entities: Vec<u32>,
    dimension: Option<f64>,
    targets: Vec<f64>,
}

/// Эскиз в DTO: плоскость и индексы принадлежащих элементов.
/// A sketch in the DTO: the plane and the indices of its members.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct SketchDto {
    plane: u32,
    entities: Vec<u32>,
    constraints: Vec<u32>,
}

/// Тело в DTO: фрейм и привязанная геометрия.
/// A body in the DTO: the frame and the attached geometry.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct BodyDto {
    frame: u32,
    attached: Vec<u32>,
}

/// Документ модели: данные вместо непрозрачных объектов.
/// The model document: data instead of opaque objects.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct ModelDto {
    version: u64,
    entities: Vec<EntityDto>,
    constraints: Vec<ConstraintDto>,
    sketches: Vec<SketchDto>,
    bodies: Vec<BodyDto>,
}

/// Журнал в DTO. / The journal in its DTO form.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub(crate) struct JournalDto {
    entries: Vec<JournalEntryDto>,
    cursor: usize,
}

/// Запись журнала в DTO. / A journal entry in the DTO.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
struct JournalEntryDto {
    var: u32,
    from: f64,
    to: f64,
}

impl VarDto {
    /// Читает переменную хранилища. / Reads a store variable.
    fn from_var(v: &Variable) -> Self {
        Self {
            value: v.value,
            status: status_code(v.status),
            scale: v.scale,
            lo: v.bounds.0,
            hi: v.bounds.1,
        }
    }

    /// Восстанавливает переменную хранилища. / Rebuilds a store variable.
    fn to_var(self) -> Variable {
        Variable {
            value: self.value,
            status: status_from_code(self.status),
            scale: self.scale,
            bounds: (self.lo, self.hi),
        }
    }
}

/// Код статуса для DTO. / The status code for the DTO.
fn status_code(s: VarStatus) -> u8 {
    match s {
        VarStatus::Free => STATUS_FREE,
        VarStatus::Fixed => STATUS_FIXED,
        VarStatus::Driven => STATUS_DRIVEN,
        VarStatus::Derived => STATUS_DERIVED,
    }
}

/// Статус по коду DTO (неизвестный код — свободная переменная).
/// The status from a DTO code (an unknown code yields a free variable).
fn status_from_code(c: u8) -> VarStatus {
    match c {
        STATUS_FIXED => VarStatus::Fixed,
        STATUS_DRIVEN => VarStatus::Driven,
        STATUS_DERIVED => VarStatus::Derived,
        _ => VarStatus::Free,
    }
}

/// Имя вида сущности. / The entity kind name.
fn entity_kind_name(k: EntityKind) -> &'static str {
    match k {
        EntityKind::Point => "Point2",
        EntityKind::Line => "Line2",
        EntityKind::Circle => "Circle2",
        EntityKind::Arc => "Arc2",
        EntityKind::Ellipse2 => "Ellipse2",
        EntityKind::EllipticArc2 => "EllipticArc2",
        EntityKind::Conic2 => "Conic2",
        EntityKind::Bezier2 => "Bezier2",
        EntityKind::BSpline => "BSpline2",
        EntityKind::Nurbs2 => "Nurbs2",
        EntityKind::Offset2 => "Offset2",
        EntityKind::Point3 => "Point3",
        EntityKind::Direction3 => "Direction3",
        EntityKind::Axis3 => "Axis3",
        EntityKind::Plane3 => "Plane3",
        EntityKind::Circle3 => "Circle3",
        EntityKind::Arc3 => "Arc3",
        EntityKind::Ellipse3 => "Ellipse3",
        EntityKind::Curve3 => "Curve3",
        EntityKind::Sphere => "Sphere",
        EntityKind::Cylinder => "Cylinder",
        EntityKind::Cone => "Cone",
        EntityKind::Torus => "Torus",
        EntityKind::NurbsSurface => "NurbsSurface",
        EntityKind::Frame3 => "Frame3",
        EntityKind::Body => "Body",
        EntityKind::WorkPlane => "WorkPlane",
        EntityKind::Derived => "Derived",
    }
}

/// Восстанавливает сущность по виду.
/// Rebuilds an entity by kind.
///
/// # Математика / Math
/// Параметры сущности живут в глобальном векторе, поэтому объект восстанавливается
/// в своём виде по умолчанию; данные вида `LineKind` и ссылки на другие сущности
/// в DTO v1 не сохраняются.
/// Entity parameters live in the global vector, so the object is rebuilt with its
/// default variant data; `LineKind` data and references to other entities are not
/// stored in DTO v1.
///
/// # Вырождения / Degeneracies
/// Вид без `Default` (ссылочные сущности `Axis3`, `Body`, `WorkPlane`, `Derived`,
/// поверхности с обязательными данными) → `None`.
/// A kind without `Default` (reference entities `Axis3`, `Body`, `WorkPlane`,
/// `Derived`, surfaces with mandatory data) yields `None`.
fn entity_from_kind(kind: EntityKind) -> Option<Box<dyn Entity>> {
    use ogcs_geometry as g;
    let e: Box<dyn Entity> = match kind {
        EntityKind::Point => Box::new(g::Point2::default()),
        EntityKind::Line => Box::new(g::Line2::default()),
        EntityKind::Circle => Box::new(g::Circle2::default()),
        EntityKind::Arc => Box::new(g::Arc2::default()),
        EntityKind::Ellipse2 => Box::new(g::Ellipse2::default()),
        EntityKind::EllipticArc2 => Box::new(g::EllipticArc2::default()),
        EntityKind::Conic2 => Box::new(g::Conic2::default()),
        EntityKind::Bezier2 => Box::new(g::Bezier2::default()),
        EntityKind::BSpline => Box::new(g::BSpline2::default()),
        EntityKind::Nurbs2 => Box::new(g::Nurbs2::default()),
        EntityKind::Point3 => Box::new(g::Point3::default()),
        EntityKind::Direction3 => Box::new(g::Direction3::default()),
        EntityKind::Curve3 => Box::new(g::Curve3::default()),
        EntityKind::Frame3 => Box::new(g::Frame3::default()),
        _ => return None,
    };
    Some(e)
}

/// Имя вида ограничения в DTO (по отладочному имени).
/// The constraint kind name in the DTO (its debug name).
fn constraint_kind_name(k: ConstraintKind) -> String {
    format!("{k:?}")
}

/// Вид ограничения по имени DTO; поддерживаются виды реестра.
/// The constraint kind for a DTO name; registry kinds are supported.
///
/// # Вырождения / Degeneracies
/// Неизвестное имя → `None`. / An unknown name yields `None`.
fn constraint_kind_from_name(s: &str) -> Option<ConstraintKind> {
    const KINDS: &[ConstraintKind] = &[
        ConstraintKind::Coincident,
        ConstraintKind::Distance,
        ConstraintKind::Angle,
        ConstraintKind::Horizontal,
        ConstraintKind::Vertical,
        ConstraintKind::Parallel,
        ConstraintKind::Perpendicular,
        ConstraintKind::Tangent,
        ConstraintKind::Concentric,
        ConstraintKind::EqualLength,
        ConstraintKind::EqualRadius,
        ConstraintKind::EqualCurvature,
        ConstraintKind::Symmetric,
        ConstraintKind::Midpoint,
        ConstraintKind::Radius,
        ConstraintKind::Diameter,
        ConstraintKind::ArcLength,
        ConstraintKind::Fix,
        ConstraintKind::Collinear,
        ConstraintKind::Coincident3,
        ConstraintKind::Distance3,
        ConstraintKind::Angle3,
        ConstraintKind::Parallel3,
        ConstraintKind::Perpendicular3,
        ConstraintKind::Concentric3,
        ConstraintKind::Symmetric3,
        ConstraintKind::Tangent3,
    ];
    KINDS.iter().copied().find(|k| format!("{k:?}") == s)
}

impl ModelDto {
    /// Снимает DTO с модели. / Captures the DTO from the model.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — таблица параметров непуста (выражения в DTO v1 не сохраняются)
    /// или переменная сущности отсутствует в хранилище.
    /// `InvalidModel` — the parameter table is not empty (expressions are not stored in
    /// DTO v1) or an entity variable is missing from the store.
    pub(crate) fn from_model(m: &Model) -> Result<Self> {
        if !m.params.params.is_empty() {
            return Err(Error::InvalidModel(
                "serde: parameter table is not serializable in this schema version",
            ));
        }
        let mut ent_index: DetMap<EntityId, u32> = DetMap::new();
        let mut entities: Vec<EntityDto> = Vec::new();
        for (id, rec) in m.entities.iter() {
            let mut vars: Vec<VarDto> = Vec::with_capacity(rec.vars.len());
            for &v in &rec.vars {
                let var = m
                    .variables
                    .get(v)
                    .ok_or(Error::InvalidModel("serde: entity variable is missing"))?;
                vars.push(VarDto::from_var(&var));
            }
            ent_index.insert(id, entities.len() as u32);
            entities.push(EntityDto {
                kind: entity_kind_name(rec.entity.kind()).to_owned(),
                vars,
            });
        }

        let mut con_index: DetMap<ogcs_core::ConstraintId, u32> = DetMap::new();
        let mut constraints: Vec<ConstraintDto> = Vec::new();
        for (id, rec) in m.constraints.iter() {
            let c = rec.constraint.as_ref();
            if constraint_kind_from_name(&constraint_kind_name(c.kind())).is_none() {
                return Err(Error::InvalidModel(
                    "serde: constraint kind is not supported by the registry",
                ));
            }
            let mut ops: Vec<u32> = Vec::with_capacity(rec.entities.len());
            for e in &rec.entities {
                match ent_index.get(e) {
                    Some(&i) => ops.push(i),
                    None => {
                        return Err(Error::InvalidModel(
                            "serde: constraint references an unknown entity",
                        ))
                    }
                }
            }
            con_index.insert(id, constraints.len() as u32);
            constraints.push(ConstraintDto {
                kind: constraint_kind_name(c.kind()),
                entities: ops,
                dimension: c.dimension(),
                targets: c.fix_targets().to_vec(),
            });
        }

        let mut sketches: Vec<SketchDto> = Vec::new();
        for (_, s) in m.sketches.iter() {
            let plane = *ent_index
                .get(&s.plane)
                .ok_or(Error::InvalidModel("serde: sketch plane is unknown"))?;
            let mut ents: Vec<u32> = Vec::with_capacity(s.entities.len());
            for e in &s.entities {
                match ent_index.get(e) {
                    Some(&i) => ents.push(i),
                    None => return Err(Error::InvalidModel("serde: sketch entity is unknown")),
                }
            }
            let mut cons: Vec<u32> = Vec::with_capacity(s.constraints.len());
            for c in &s.constraints {
                match con_index.get(c) {
                    Some(&i) => cons.push(i),
                    None => return Err(Error::InvalidModel("serde: sketch constraint is unknown")),
                }
            }
            sketches.push(SketchDto {
                plane,
                entities: ents,
                constraints: cons,
            });
        }

        let mut bodies: Vec<BodyDto> = Vec::new();
        for (_, b) in m.bodies.iter() {
            let frame = *ent_index
                .get(&b.frame)
                .ok_or(Error::InvalidModel("serde: body frame is unknown"))?;
            let mut attached: Vec<u32> = Vec::with_capacity(b.attached.len());
            for e in &b.attached {
                match ent_index.get(e) {
                    Some(&i) => attached.push(i),
                    None => return Err(Error::InvalidModel("serde: body attachment is unknown")),
                }
            }
            bodies.push(BodyDto { frame, attached });
        }

        Ok(Self {
            version: m.version,
            entities,
            constraints,
            sketches,
            bodies,
        })
    }

    /// Восстанавливает модель из DTO. / Rebuilds the model from the DTO.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — неизвестный вид сущности или ограничения, несовпадение числа
    /// переменных, отказ фабрики ограничений.
    /// `InvalidModel` — an unknown entity or constraint kind, a variable-count
    /// mismatch, or a constraint-factory refusal.
    pub(crate) fn into_model(self) -> Result<Model> {
        let mut m = Model::new();
        let mut ids: Vec<EntityId> = Vec::with_capacity(self.entities.len());
        for e in &self.entities {
            let kind = parse_entity_kind(&e.kind)?;
            let mut init: Vec<f64> = Vec::with_capacity(e.vars.len());
            for v in &e.vars {
                init.push(v.value);
            }
            let object = entity_from_kind(kind).ok_or(Error::InvalidModel(
                "serde: entity kind is not reconstructible",
            ))?;
            let id = m.add_entity_obj(object, &init);
            let vars = m.vars_of(id).to_vec();
            if vars.len() != e.vars.len() {
                return Err(Error::InvalidModel("serde: entity variable count mismatch"));
            }
            for (v, dto) in vars.iter().zip(e.vars.iter()) {
                if !m.variables.set(*v, dto.to_var()) {
                    return Err(Error::InvalidModel("serde: entity variable is missing"));
                }
            }
            ids.push(id);
        }

        let registry = Registry::builtin();
        for c in &self.constraints {
            let kind = constraint_kind_from_name(&c.kind)
                .ok_or(Error::InvalidModel("serde: unknown constraint kind"))?;
            let mut ops: Vec<EntityId> = Vec::with_capacity(c.entities.len());
            for &i in &c.entities {
                match ids.get(i as usize) {
                    Some(&e) => ops.push(e),
                    None => {
                        return Err(Error::InvalidModel("serde: constraint operand is unknown"))
                    }
                }
            }
            let args = ConstraintArgs {
                entities: ops,
                value: c.dimension,
                targets: c.targets.clone(),
                ..ConstraintArgs::default()
            };
            let object = registry.create(kind, &args)?;
            m.add_constraint_obj(object);
        }

        let con_ids: Vec<ogcs_core::ConstraintId> = m.constraint_ids().collect();
        for s in &self.sketches {
            let plane = *ids
                .get(s.plane as usize)
                .ok_or(Error::InvalidModel("serde: sketch plane is unknown"))?;
            let mut entities: Vec<EntityId> = Vec::with_capacity(s.entities.len());
            for &i in &s.entities {
                match ids.get(i as usize) {
                    Some(&e) => entities.push(e),
                    None => return Err(Error::InvalidModel("serde: sketch entity is unknown")),
                }
            }
            let mut constraints: Vec<ogcs_core::ConstraintId> =
                Vec::with_capacity(s.constraints.len());
            for &i in &s.constraints {
                match con_ids.get(i as usize) {
                    Some(&c) => constraints.push(c),
                    None => return Err(Error::InvalidModel("serde: sketch constraint is unknown")),
                }
            }
            m.sketches.insert(Sketch {
                plane,
                entities,
                constraints,
            });
        }

        for b in &self.bodies {
            let frame = *ids
                .get(b.frame as usize)
                .ok_or(Error::InvalidModel("serde: body frame is unknown"))?;
            let mut attached: Vec<EntityId> = Vec::with_capacity(b.attached.len());
            for &i in &b.attached {
                match ids.get(i as usize) {
                    Some(&e) => attached.push(e),
                    None => return Err(Error::InvalidModel("serde: body attachment is unknown")),
                }
            }
            m.bodies.insert(Body { frame, attached });
        }

        m.version = self.version;
        Ok(m)
    }
}

/// Разбирает имя вида сущности. / Parses an entity kind name.
///
/// # Ошибки / Errors
/// `InvalidModel` — неизвестное имя. / `InvalidModel` — an unknown name.
fn parse_entity_kind(s: &str) -> Result<EntityKind> {
    const KINDS: &[EntityKind] = &[
        EntityKind::Point,
        EntityKind::Line,
        EntityKind::Circle,
        EntityKind::Arc,
        EntityKind::Ellipse2,
        EntityKind::EllipticArc2,
        EntityKind::Conic2,
        EntityKind::Bezier2,
        EntityKind::BSpline,
        EntityKind::Nurbs2,
        EntityKind::Offset2,
        EntityKind::Point3,
        EntityKind::Direction3,
        EntityKind::Axis3,
        EntityKind::Plane3,
        EntityKind::Circle3,
        EntityKind::Arc3,
        EntityKind::Ellipse3,
        EntityKind::Curve3,
        EntityKind::Sphere,
        EntityKind::Cylinder,
        EntityKind::Cone,
        EntityKind::Torus,
        EntityKind::NurbsSurface,
        EntityKind::Frame3,
        EntityKind::Body,
        EntityKind::WorkPlane,
        EntityKind::Derived,
    ];
    KINDS
        .iter()
        .copied()
        .find(|k| entity_kind_name(*k) == s)
        .ok_or(Error::InvalidModel("serde: unknown entity kind"))
}

impl JournalDto {
    /// Снимает DTO с журнала. / Captures the DTO from the journal.
    pub(crate) fn from_journal(j: &Journal) -> Self {
        let mut entries: Vec<JournalEntryDto> = Vec::new();
        for e in j.entries() {
            match e {
                JournalEntry::SetValue { var, from, to } => entries.push(JournalEntryDto {
                    var: var.index() as u32,
                    from: *from,
                    to: *to,
                }),
            }
        }
        Self {
            entries,
            cursor: j.cursor(),
        }
    }

    /// Восстанавливает журнал из DTO. / Rebuilds the journal from the DTO.
    ///
    /// # Ошибки / Errors
    /// `InvalidModel` — курсор вне диапазона записей.
    /// `InvalidModel` — the cursor is outside the entry range.
    pub(crate) fn into_journal(self) -> Result<Journal> {
        if self.cursor > self.entries.len() {
            return Err(Error::InvalidModel("serde: journal cursor is out of range"));
        }
        let mut entries: Vec<JournalEntry> = Vec::with_capacity(self.entries.len());
        for e in &self.entries {
            entries.push(JournalEntry::SetValue {
                var: var_from_index(e.var as usize),
                from: e.from,
                to: e.to,
            });
        }
        Ok(Journal::from_parts(entries, self.cursor))
    }
}

/// Собирает `VarId` по индексу слота.
/// Builds a `VarId` from a slot index.
///
/// # Допущение / Assumption
/// Публичного конструктора `Id` нет, поэтому используется локальная арена: индекс
/// совпадает с индексом слота, поколение — начальное.
/// There is no public `Id` constructor, so a local arena is used: the index matches
/// the slot index and the generation is the initial one.
fn var_from_index(i: usize) -> VarId {
    let mut arena = ogcs_core::Arena::<ogcs_core::VarTag>::new();
    let mut last = arena.insert(ogcs_core::VarTag);
    for _ in 0..i {
        last = arena.insert(ogcs_core::VarTag);
    }
    last
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogcs_geometry::Point2;

    fn two_points() -> Model {
        let mut m = Model::new();
        let a = m.add_entity_obj(Box::new(Point2), &[1.0, 2.0]);
        let b = m.add_entity_obj(Box::new(Point2), &[4.0, 6.0]);
        let args = ConstraintArgs {
            entities: vec![a, b],
            value: Some(5.0),
            ..ConstraintArgs::default()
        };
        let c = Registry::builtin()
            .create(ConstraintKind::Distance, &args)
            .expect("distance constraint");
        m.add_constraint_obj(c);
        m
    }

    #[test]
    fn model_dto_round_trips_entities_and_constraints() {
        let m = two_points();
        let dto = ModelDto::from_model(&m).expect("dto");
        let back = dto.into_model().expect("model");
        assert_eq!(back.entity_ids().count(), 2);
        assert_eq!(back.constraint_ids().count(), 1);
        assert_eq!(back.variables.x().first().copied(), Some(1.0));
        assert_eq!(back.variables.x().get(3).copied(), Some(6.0));
    }

    #[test]
    fn model_dto_preserves_dimension_value() {
        let m = two_points();
        let back = ModelDto::from_model(&m)
            .expect("dto")
            .into_model()
            .expect("model");
        let cid = back.constraint_ids().next().expect("constraint");
        let c = back.constraint(cid).expect("lookup");
        assert_eq!(c.dimension(), Some(5.0));
        assert_eq!(c.kind(), ConstraintKind::Distance);
    }

    #[test]
    fn model_dto_preserves_variable_status_and_bounds() {
        let mut m = Model::new();
        let id = m.add_entity_obj(Box::new(Point2), &[3.0, 4.0]);
        let v = m.vars_of(id)[0];
        let var = Variable {
            value: 3.0,
            status: VarStatus::Fixed,
            scale: 2.0,
            bounds: (0.0, 10.0),
        };
        assert!(m.variables.set(v, var));
        let back = ModelDto::from_model(&m)
            .expect("dto")
            .into_model()
            .expect("model");
        let entity = back.entity_ids().next().expect("entity");
        let w = back.vars_of(entity)[0];
        let got = back.variables.get(w).expect("variable");
        assert_eq!(got.status, VarStatus::Fixed);
        assert_eq!(got.scale, 2.0);
        assert_eq!(got.bounds, (0.0, 10.0));
    }

    #[test]
    fn model_dto_preserves_fix_targets() {
        let mut m = Model::new();
        let a = m.add_entity_obj(Box::new(Point2), &[0.0, 0.0]);
        let c =
            ogcs_constraints::d2::fix::Fix2::new(a, ogcs_constraints::FixMode::Full, &[1.0, 2.0]);
        m.add_constraint_obj(Box::new(c));
        let back = ModelDto::from_model(&m)
            .expect("dto")
            .into_model()
            .expect("model");
        let cid = back.constraint_ids().next().expect("constraint");
        assert_eq!(
            back.constraint(cid).expect("lookup").fix_targets(),
            &[1.0, 2.0]
        );
    }

    #[test]
    fn model_dto_preserves_line_end_selector() {
        use ogcs_constraints::d2::coincident::{Coincident2, LineEnd};
        use ogcs_geometry::Line2;
        let mut m = Model::new();
        let p = m.add_entity_obj(Box::new(Point2), &[4.0, 1.0]);
        let l = m.add_entity_obj(Box::new(Line2::default()), &[0.0, 0.0, 4.0, 0.0]);
        m.add_constraint_obj(Box::new(Coincident2::at_line_end(p, l, LineEnd::End)));
        let back = ModelDto::from_model(&m)
            .expect("dto")
            .into_model()
            .expect("model");
        let cid = back.constraint_ids().next().expect("constraint");
        let con = back.constraint(cid).expect("lookup");
        assert_eq!(con.fix_targets(), &[1.0]);
        assert_eq!(con.entities(), &[p, l]);
    }

    #[test]
    fn model_dto_keeps_version() {
        let m = two_points();
        assert_eq!(m.version, 3);
        let back = ModelDto::from_model(&m)
            .expect("dto")
            .into_model()
            .expect("model");
        assert_eq!(back.version, 3);
    }

    #[test]
    fn journal_dto_round_trips_entries_and_cursor() {
        let mut j = Journal::new();
        j.push(JournalEntry::SetValue {
            var: var_from_index(0),
            from: 1.0,
            to: 2.0,
        });
        j.push(JournalEntry::SetValue {
            var: var_from_index(1),
            from: 3.0,
            to: 4.0,
        });
        let dto = JournalDto::from_journal(&j);
        let back = dto.into_journal().expect("journal");
        assert_eq!(back.entries(), j.entries());
        assert_eq!(back.cursor(), j.cursor());
    }
}
