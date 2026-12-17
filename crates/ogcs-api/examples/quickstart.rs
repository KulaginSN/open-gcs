// SPDX-License-Identifier: MIT
//! Пример использования публичного API OGCS. / An example of the public OGCS API.
//!
//! Запуск / Run: `cargo run -p ogcs-api --example quickstart`.

use ogcs_api::prelude::*;
use ogcs_core::EntityId;

fn main() -> Result<()> {
    // --- 1. Эскиз через транзакцию и построитель ---
    let mut session = Session::new(Settings::precise());
    let (a, b) = {
        let mut tx = session.begin();
        let mut sk = tx.sketch_on_plane(PlaneRef::XY);
        let a = sk.point(0.0, 0.0);
        let b = sk.point(10.0, 0.0);
        let c = sk.point(10.0, 5.0);
        let d = sk.point(0.0, 5.0);
        let ab = sk.line(a, b);
        let bc = sk.line(b, c);
        let cd = sk.line(c, d);
        let da = sk.line(d, a);
        sk.distance(a, b, 10.0);
        sk.distance(b, c, 5.0);
        sk.horizontal(ab);
        sk.horizontal(cd);
        sk.vertical(bc);
        sk.vertical(da);
        sk.fix(a);
        sk.finish();
        tx.commit()?;
        (a, b)
    };

    // --- 2. Решение и отчёт ---
    let report = session.solve()?;
    println!("status: {:?}", report.status);
    println!(
        "dof: total={} remaining={}",
        report.dof.total, report.dof.remaining
    );
    println!("max_residual: {:.3e}", report.max_residual);
    println!("conflicts: {}", report.conflicts.len());

    // --- 3. Запросы к модели ---
    let pos = session.position(a);
    println!("a = ({:.3}, {:.3})", pos.x, pos.y);
    let status = session.status(EntityHandle::from_u64(a.as_u64()));
    println!("a status: {status:?}");
    println!("redundant: {}", session.redundant().len());
    println!("free motions: {}", session.free_motions().len());
    let explanation = session.explain();
    println!("explanation: {}", explanation.summary);

    // --- 4. Перетаскивание точки ---
    let target = DragTarget::Point(EntityId::from_u64(b.as_u64()));
    let mut drag = session.begin_drag(target)?;
    let frame = drag.move_to(Vec2 { x: 12.0, y: 1.0 }, 0.016)?;
    println!(
        "drag frame: residual={:.3e} exact={}",
        frame.residual, frame.exact
    );
    let _done = drag.finish()?;

    // --- 5. Отмена/повтор и удобный слой Session ---
    session.undo()?;
    session.redo()?;

    let mut quick = Session::new(Settings::default());
    let p0 = quick.add_point(0.0, 0.0)?;
    let p1 = quick.add_point(4.0, 0.0)?;
    let line = quick.add_line(p0, p1)?;
    quick.add_distance(p0, p1, 4.0)?;
    quick.add_horizontal(line)?;
    quick.fix(p0)?;
    let r = quick.drag_update(5.0, 2.0, 0.016)?;
    println!("drag_update: {:?}", r.status);

    // --- 6. Сборка (тела и сопряжения) ---
    let mut assembly_session = Session::new(Settings::default());
    {
        let mut tx = assembly_session.begin();
        let mut asm = tx.assembly();
        let root = asm.body(Transform3::default());
        let child = asm.body(Transform3::default());
        asm.insert(root, child);
        asm.finish();
        tx.commit()?;
    }

    // --- 7. Бюджет ---
    let mut timed = Session::new(Settings::robust());
    let _ = timed.solve_with(&Budget::interactive())?;
    Ok(())
}
