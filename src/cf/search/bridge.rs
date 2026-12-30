// Drive Makoto's black-box minimizer from another program, one line per call.
// Arguments: call budget, then the largest value of each integer coordinate.
// Prints "ask x0 x1 ..." and reads that point's integer cost from standard input.
use std::io::{self, BufRead, Write};

#[allow(dead_code)]
#[path = "@MINIMIZE@"]
mod minimize;

fn join(x: &[u128]) -> String {
    x.iter().map(u128::to_string).collect::<Vec<_>>().join(" ")
}

fn main() -> Result<(), String> {
    let args: Vec<u128> = std::env::args()
        .skip(1)
        .map(|s| s.parse().map_err(|e| format!("{s}: {e}")))
        .collect::<Result<_, String>>()?;
    let (budget, maxes) = args.split_first().ok_or("give a budget and the axis limits")?;
    let mut replies = io::stdin().lock().lines();
    let best = minimize::minimize(maxes, *budget as usize, None, |x| {
        println!("ask {}", join(x));
        io::stdout().flush().map_err(|e| e.to_string())?;
        let line = replies.next().ok_or("no reply")?.map_err(|e| e.to_string())?;
        line.trim().parse().map_err(|e| format!("{line}: {e}"))
    })?;
    println!("best {} {} {}", best.value, best.evaluations, join(&best.input));
    Ok(())
}
