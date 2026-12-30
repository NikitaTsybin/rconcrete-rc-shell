//! cargo run --release --example rotation_100 [-- 12589]
mod input;

use input::{cases, plan, Case};
use std::thread;

const TOL_CM2: f64 = 0.001;
fn rotate([x, y, s]: [f64; 3]) -> [f64; 3] {
    let m = (x + y) / 2.;
    [m - s, m + s, (x - y) / 2.]
}
fn diff(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max)
}
struct Comparison {
    a: [f64; 4],
    b: [f64; 4],
    change: f64,
    regression: f64,
}
fn run(c: &Case) -> Result<Comparison, String> {
    let d = c.demands();
    let mut turned = d.clone();
    for pair in &mut turned {
        for f in [&mut pair.design, &mut pair.design_long] {
            f.n = rotate(f.n);
            f.m = rotate(f.m);
        }
    }
    let p = plan(c.h_mm, 0.);
    let r = plan(c.h_mm, 45.);
    // Два самостоятельных поиска. Ожидаемые площади в поиск не передаются.
    let x = p
        .design_strength(&d)
        .map_err(|e| format!("подбор 0° — {e}"))?;
    let y = r
        .design_strength(&turned)
        .map_err(|e| format!("подбор 45° — {e}"))?;
    let a = [1, 2, 3, 4].map(|i| x.areas[&i]);
    let b = [1, 2, 3, 4].map(|i| y.areas[&i]);
    if !a.iter().chain(&b).all(|v| v.is_finite() && *v > 0.) {
        return Err("некорректная площадь".into());
    }
    r.check_strength(&turned, &a)
        .map_err(|e| format!("0° → 45° — {e}"))?;
    p.check_strength(&d, &b)
        .map_err(|e| format!("45° → 0° — {e}"))?;
    if x.layers.len() != c.rows || y.layers.len() != c.rows {
        return Err(format!(
            "ожидалось {} рядов, получено {} и {}",
            c.rows,
            x.layers.len(),
            y.layers.len()
        ));
    }
    Ok(Comparison {
        a,
        b,
        change: diff(a, b),
        regression: diff(a, c.areas_0).max(diff(b, c.areas_45)),
    })
}

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let id = args
        .next()
        .map(|s| s.parse::<u32>())
        .transpose()
        .map_err(|_| "Укажите номер КЭ")?;
    if args.next().is_some() {
        return Err("Допускается один номер КЭ".into());
    }
    let mut data = cases();
    if data.len() != 100 {
        return Err("В наборе должно быть 100 КЭ".into());
    }
    if let Some(i) = id {
        data.retain(|c| c.id == i);
        if data.len() != 1 {
            return Err(format!("КЭ {i} отсутствует в наборе"));
        }
    }
    let workers = thread::available_parallelism()
        .map_or(1, usize::from)
        .min(4)
        .min(data.len());
    let mut results = thread::scope(|s| {
        let mut jobs = vec![];
        for j in 0..workers {
            let part = data.iter().skip(j).step_by(workers);
            jobs.push(s.spawn(move || part.map(|c| (c, run(c))).collect::<Vec<_>>()));
        }
        jobs.into_iter()
            .flat_map(|job| job.join().unwrap())
            .collect::<Vec<_>>()
    });
    results.sort_by_key(|(c, _)| c.id);
    println!("КЭ;h_mm;РСУ;Ряды;Xниз_0;Xверх_0;Yниз_0;Yверх_0;Xниз_45;Xверх_45;Yниз_45;Yверх_45;Δповорот;Δэталон;Статус");
    let mut errors = 0;
    let mut worst = (0., 0);
    for (c, v) in results {
        print!("{};{};{};{};", c.id, c.h_mm, c.loads.len(), c.rows);
        match v {
            Err(e) => {
                errors += 1;
                println!(";;;;;;;;;;{e}");
            }
            Ok(res) => {
                for x in res.a.into_iter().chain(res.b) {
                    print!("{x:.9};");
                }
                if res.change > worst.0 {
                    worst = (res.change, c.id);
                }
                let ok = res.change <= TOL_CM2 && res.regression <= TOL_CM2;
                if !ok {
                    errors += 1;
                }
                println!(
                    "{:.9e};{:.9e};{}",
                    res.change,
                    res.regression,
                    if ok {
                        "OK"
                    } else {
                        "Проверить площади"
                    }
                );
            }
        }
    }
    if errors > 0 {
        return Err(format!("Не прошли {errors} КЭ из {}", data.len()));
    }
    eprintln!(
        "{} КЭ, {} пар РСУ, {} взаимных проверок. Максимум ΔA = {:.9} см²/м{}",
        data.len(),
        data.iter().map(|c| c.loads.len()).sum::<usize>(),
        2 * data.len(),
        worst.0,
        if worst.0 > 0. {
            format!(" (КЭ {})", worst.1)
        } else {
            String::new()
        }
    );
    Ok(())
}
