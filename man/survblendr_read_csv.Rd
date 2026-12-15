\name{survblendr_read_csv}
\alias{survblendr_read_csv}
\title{Read user-provided survival data}
\usage{
survblendr_read_csv(
  file,
  time_col = "time",
  status_col = "status",
  id_col = NULL,
  event_value = 1
)
}
\arguments{
\item{file}{CSV path.}

\item{time_col}{Column name for time.}

\item{status_col}{Column name for status.}

\item{id_col}{Optional id column name; if NULL, a sequence is created.}

\item{event_value}{Value in \code{status_col} that means "event" (default 1).}
}
\value{
A data.frame with columns \code{id}, \code{time}, \code{status}.
}
\description{
Reads a CSV and returns a standardized data.frame with columns
\code{id} (optional), \code{time}, \code{status}. \code{status} is coerced to 0/1 with
\code{event_value} indicating the event label in the file.
}
