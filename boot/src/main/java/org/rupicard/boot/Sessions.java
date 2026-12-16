package org.rupicard.boot;

import java.util.Arrays;

/**
 * Suspendable pull sessions (PLAN-v2 2.2; docs/BOUNDARY.md, "Sessions").
 *
 * <p>Java never calls Rust. When a Java computation (an HTSJDK chain) needs an answer from Rust,
 * it runs on the session's own daemon thread, the pump, and suspends: the call that resumed it
 * returns NEED_INPUT(session, demand), and Rust answers with a later RESUME. Main and pump hand
 * control to each other through a rendezvous and are never runnable at the same time. Every
 * operation on a session's objects runs on its pump: the body, the tasks Rust sends while it is
 * suspended, and the unwinding on CLOSE.
 *
 * <p>Payloads: a step that leaves the session suspended answers NEED_INPUT with i64 session, then
 * the demand; a body that returns answers OK with i64 session, then its result; a body whose stock
 * code throws ({@link Stock.Raised}) answers EXCEPTION (a token) and the session is finished; any
 * other Throwable of a body or a task is a PROTOCOL error. A finished or suspended session must
 * still be closed.
 */
public final class Sessions {
    private Sessions() {}

    /** Writes an answer into the response, so that it needs no array of its own. */
    public interface Answer {
        void write(Out out);
    }

    /** What runs on the pump. */
    public interface Body {
        /**
         * @param pump the session's pump, to suspend with {@link Pump#need}
         * @param input the input of the first RESUME
         * @return the result delivered with OK
         */
        byte[] run(Pump pump, byte[] input) throws Stock.Raised;
    }

    /** Work Rust asks the pump to do while the body is suspended. */
    public interface Task {
        /** @return the response; what its stock code raises answers EXCEPTION */
        byte[] run() throws Stock.Raised;
    }

    /** Thrown on the pump out of {@link Pump#need} when Rust closes a suspended session. */
    public static final class Closed extends Error {
        private static final long serialVersionUID = 1L;

        public Closed() {
            super("session closed", null, false, false);
        }
    }

    private static final int CREATED = 0;
    private static final int RUNNING = 1;
    private static final int WAITING = 2;
    private static final int FINISHED = 3;
    private static final int CLOSED = 4;

    // messages to the pump
    private static final int M_INPUT = 1;
    private static final int M_TASK = 2;
    private static final int M_CLOSE = 3;
    // posts to main
    private static final int P_NEED = 1;
    private static final int P_DONE = 2;
    private static final int P_FAILED = 3;
    private static final int P_TASK_DONE = 4;
    private static final int P_TASK_FAILED = 5;
    private static final int P_CLOSED = 6;

    /** The pump side of a session. */
    public static final class Pump {
        private final Session s;

        private Pump(final Session s) {
            this.s = s;
        }

        /**
         * Suspends the body: Rust receives NEED_INPUT with {@code demand}. Runs the tasks Rust sends
         * meanwhile. Returns the next RESUME's input, or throws {@link Closed}.
         */
        public byte[] need(final byte[] demand) {
            return need(out -> out.bytes(demand));
        }

        /**
         * Suspends the body as {@link #need(byte[])} does. Main writes the demand, once, while the
         * pump waits: it may use only what the pump has finished, and no stock object.
         */
        public byte[] need(final Answer demand) {
            return s.needFromPump(demand);
        }

        /** The session id. */
        public long id() {
            return s.id;
        }

        /** True when called on this session's pump thread. */
        public boolean onPump() {
            return Thread.currentThread() == s.thread;
        }
    }

    private static final class PumpThread extends Thread {
        PumpThread(final Runnable body, final long id) {
            // stack size 0: the JVM's thread stack size, the one -Xss sets for main as well
            super(null, body, "rupicard-pump-" + (id & Kind.COUNT), 0);
            setDaemon(true);
        }
    }

    /** True for the thread of a session. */
    static boolean isPump(final Thread t) {
        return t instanceof PumpThread;
    }

    private static final class Session {
        final long id;
        final Thread thread;
        final Object lock = new Object();
        int state = CREATED;
        boolean pumpTurn;
        int msg;
        byte[] msgInput;
        Task msgTask;
        int post;
        /** What main writes; null once it has. */
        Answer postAnswer;
        Throwable postError;
        boolean closing;

        Session(final long id, final Body body) {
            this.id = id;
            final Pump pump = new Pump(this);
            this.thread = new PumpThread(() -> pumpMain(body, pump), id);
        }

        private void pumpMain(final Body body, final Pump pump) {
            byte[] input;
            synchronized (lock) {
                input = msgInput;
                msgInput = null;
            }
            int kind;
            Answer answer = null;
            Throwable err = null;
            try {
                answer = holding(body.run(pump, input));
                kind = P_DONE;
            } catch (final Closed c) {
                kind = P_CLOSED;
            } catch (final Throwable t) {
                // Stock.Raised, or a failure of ours: raise() tells them apart. Also one thrown while
                // the body unwound from CLOSE
                kind = P_FAILED;
                err = t;
            }
            synchronized (lock) {
                post = kind;
                postAnswer = answer;
                postError = err;
                pumpTurn = false;
                lock.notifyAll();
            }
        }

        private static Answer holding(final byte[] result) {
            return out -> out.bytes(result == null ? new byte[0] : result);
        }

        /** Pump: post to main and wait for the next message; tasks run here. */
        byte[] needFromPump(final Answer demand) {
            if (Thread.currentThread() != thread) {
                throw new IllegalStateException("Pump.need called off the pump thread");
            }
            if (closing) {
                throw new Closed();
            }
            int kind = P_NEED;
            Answer answer = demand;
            Throwable err = null;
            while (true) {
                final Task task;
                synchronized (lock) {
                    post = kind;
                    postAnswer = answer;
                    postError = err;
                    pumpTurn = false;
                    lock.notifyAll();
                    waitFor(true);
                    if (msg == M_INPUT) {
                        final byte[] in = msgInput;
                        msgInput = null;
                        return in;
                    }
                    if (msg == M_CLOSE) {
                        closing = true;
                        throw new Closed();
                    }
                    task = msgTask;
                    msgTask = null;
                }
                try {
                    answer = holding(task.run());
                    kind = P_TASK_DONE;
                    err = null;
                } catch (final Closed c) {
                    throw c;
                } catch (final Throwable t) {
                    answer = null;
                    kind = P_TASK_FAILED;
                    err = t;
                }
            }
        }

        /** Waits, holding the lock, until it is the given side's turn. Never interrupted out. */
        private void waitFor(final boolean pump) {
            boolean interrupted = false;
            while (pumpTurn != pump) {
                try {
                    lock.wait();
                } catch (final InterruptedException e) {
                    interrupted = true;
                }
            }
            if (interrupted) {
                Thread.currentThread().interrupt();
            }
        }

        /** Main: send a message to the pump (starting it if needed) and wait for its post. */
        void send(final int m, final byte[] input, final Task task) {
            synchronized (lock) {
                msg = m;
                msgInput = input;
                msgTask = task;
                pumpTurn = true;
                if (state == CREATED) {
                    state = RUNNING;
                    thread.start();
                } else {
                    state = RUNNING;
                    lock.notifyAll();
                }
                waitFor(false);
            }
        }
    }

    /** The open sessions. Their numbers count 1, 2, ... and none is given out twice (L171). */
    private static Session[] table = new Session[8];
    private static long next = 1;

    private static synchronized long register(final Body body) {
        int i = 0;
        while (i < table.length && table[i] != null) {
            i++;
        }
        if (i == table.length) {
            table = Arrays.copyOf(table, 2 * i);
        }
        final Session s = new Session(Kind.number(Kind.SESSION, next), body);
        next++;
        table[i] = s;
        Tally.sessionOpened();
        return s.id;
    }

    private static synchronized Session get(final long id) {
        final long count = Kind.count(Kind.SESSION, id);
        for (final Session s : table) {
            if (s != null && (s.id & Kind.COUNT) == count) {
                return s;
            }
        }
        throw new ProtocolError("unknown session " + count);
    }

    private static synchronized void remove(final Session s) {
        for (int i = 0; i < table.length; i++) {
            if (table[i] == s) {
                table[i] = null;
            }
        }
    }

    /** OPEN (called by a family's open operation): answers OK with i64 session. */
    public static int open(final Body body, final Out out) {
        final long id = register(body);
        out.i64(id);
        return Status.OK;
    }

    /** RESUME: starts or continues the body with {@code input}. */
    public static int resume(final long id, final byte[] input, final Out out) throws Stock.Raised {
        final Session s = get(id);
        if (s.state != CREATED && s.state != WAITING) {
            throw new ProtocolError(Kind.text(id) + " cannot be resumed (state " + s.state + ")");
        }
        s.send(M_INPUT, input, null);
        return answer(s, out);
    }

    /** TASK: runs {@code task} on the pump of a suspended session. */
    public static int task(final long id, final Task task, final Out out) throws Stock.Raised {
        final Session s = get(id);
        if (s.state != WAITING) {
            throw new ProtocolError(Kind.text(id) + " is not suspended (state " + s.state + ")");
        }
        s.send(M_TASK, null, task);
        return answer(s, out);
    }

    /** True when {@code id} names a session that is suspended (state WAITING). */
    public static boolean suspended(final long id) {
        return get(id).state == WAITING;
    }

    private static int answer(final Session s, final Out out) throws Stock.Raised {
        final Answer answer = s.postAnswer;
        s.postAnswer = null;
        switch (s.post) {
            case P_NEED:
                s.state = WAITING;
                out.i64(s.id);
                answer.write(out);
                return Status.NEED_INPUT;
            case P_TASK_DONE:
                s.state = WAITING;
                answer.write(out);
                return Status.OK;
            case P_TASK_FAILED:
                s.state = WAITING;
                throw raise(s.postError);
            case P_DONE:
                s.state = FINISHED;
                join(s);
                out.i64(s.id);
                answer.write(out);
                return Status.OK;
            case P_FAILED:
                s.state = FINISHED;
                join(s);
                throw raise(s.postError);
            default:
                throw new ProtocolError(Kind.text(s.id) + ": unexpected post " + s.post);
        }
    }

    /** CLOSE: unwinds a suspended body on its pump (finally blocks run there) and ends it. */
    public static int close(final long id, final Out out) throws Stock.Raised {
        final Session s = get(id);
        Stock.Raised raised = null;
        if (s.state == WAITING) {
            s.send(M_CLOSE, null, null);
            join(s);
            if (s.post == P_FAILED) {
                raised = raise(s.postError);
            } else if (s.post != P_CLOSED && s.post != P_DONE) {
                throw new ProtocolError(Kind.text(id) + ": unexpected post " + s.post + " on close");
            }
        } else if (s.state == RUNNING || s.state == CLOSED) {
            throw new ProtocolError(Kind.text(id) + " cannot be closed (state " + s.state + ")");
        }
        s.state = CLOSED;
        remove(s);
        Tally.sessionClosed();
        if (raised != null) {
            throw raised;
        }
        return Status.OK;
    }

    /** What came from the pump: raised by stock's code (a token), or a failure of ours (PROTOCOL). */
    private static Stock.Raised raise(final Throwable t) {
        if (t instanceof Stock.Raised) {
            return (Stock.Raised) t;
        }
        throw ProtocolError.of("a session failed", t);
    }

    private static void join(final Session s) {
        boolean interrupted = false;
        while (s.thread.isAlive()) {
            try {
                s.thread.join();
            } catch (final InterruptedException e) {
                interrupted = true;
            }
        }
        if (interrupted) {
            Thread.currentThread().interrupt();
        }
    }
}
