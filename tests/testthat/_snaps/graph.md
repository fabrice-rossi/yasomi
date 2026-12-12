# a graph is projected onto the super-clusters (#22)

    Code
      print(projection)
    Output
      
      -- Graph projected on a self-organising map --
      
      * 3 vertices, one per non-empty super-cluster.
      * 2 edges between them, of total weight 5; total weight of the edges within the
        super-clusters: 295.

---

    Code
      print(project_graph(map, edges))
    Output
      
      -- Graph projected on a self-organising map --
      
      * 10 vertices, one per non-empty unit.
      * 11 edges between them, of total weight 32; total weight of the edges within
        the units: 268.

# invalid graphs are reported (#22)

    Code
      project_graph(map, matrix(0, 10, 10))
    Condition
      Error in `project_graph()`:
      ! `graph` must have one vertex per training observation
      x It has 10 vertices, expected 150.

---

    Code
      project_graph(map, cbind(1:3, c(2, 3, 200)))
    Condition
      Error in `project_graph()`:
      ! The ends of the edges of `graph` must be training observations
      x 1 edge has an end that is not an index or the name of a training observation.

---

    Code
      project_graph(map, list(1, 2))
    Condition
      Error in `project_graph()`:
      ! `graph` must be an igraph object, an adjacency matrix or an edge list
      x It is a list.

---

    Code
      project_graph(map, data.frame(1:2, 2:3, c("a", "b")))
    Condition
      Error in `project_graph()`:
      ! The weights of the edges of `graph` must be numbers.

