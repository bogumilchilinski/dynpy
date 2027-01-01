from abc import ABC, abstractmethod
from typing import List, Optional, Any
from datetime import datetime
import requests
from urllib.parse import urlencode

from typing import Any, Dict, Optional


class Project(ABC):
    """
    Abstract base class representing a generic issue-tracking project
    (GitHub, Redmine, Jira, etc.).

    This class defines a common interface for project backends.
    """
    
    _project_url = "https://pmt.example.com"
    _te_endpoint = "/time_entries.json"
    _api_key = None

    def __init__(self, project_name: Optional[str] = None,api_key: Optional[str] = None):
        self._project_name = project_name
        self._api_key = api_key
        self.__class__._api_key = api_key

    # ------------------------------------------------------------------
    # CONNECTION LIFECYCLE
    # ------------------------------------------------------------------

    #@abstractmethod
    def open(self) -> None:
        """Open connection to the backend system."""
        pass

    #@abstractmethod
    def close(self) -> None:
        """Close connection to the backend system."""
        pass

    # ------------------------------------------------------------------
    # PROJECT ACCESS
    # ------------------------------------------------------------------

    #@abstractmethod
    def get_project(self) -> Any:
        """Return backend-specific project object."""
        pass

    # ------------------------------------------------------------------
    # ISSUES
    # ------------------------------------------------------------------

    #@abstractmethod
    def get_issues(
        self,
        state: str = "all",
        assignee: Optional[str] = None,
        since: Optional[datetime] = None,
        sort: Optional[str] = None,
    ) -> List[Any]:
        """Returns a list of issues."""
        pass

    def get_time_entries(
        self,
        issue: Optional[str] = None,
        assignee: Optional[str] = None,
        since: Optional[datetime] = None,
        sort: Optional[str] = None,
    ) -> List[Any]:

        """Returns a list of time entries."""
        
        
        base_url = f"{self._project_url.rstrip('/')}{self._te_endpoint}"
        
        # parametry zapytania GET
        params = urlencode({"issue_id": issue})
        url = f"{base_url}?{params}"

        req_result = self._request_data('GET',url)
        
        return req_result



    #@abstractmethod
    def get_issue(self, issue_id: int) -> Any:
        """Return a single issue by its ID or number."""
        pass

    # ------------------------------------------------------------------
    # ISSUE MODIFICATION
    # ------------------------------------------------------------------

    #@abstractmethod
    def create_issue(
        self,
        title: str,
        description: Optional[str] = None,
        assignee: Optional[str] = None,
        labels: Optional[List[str]] = None,
    ) -> Any:
        """Create a new issue."""
        pass

    #@abstractmethod
    def close_issue(self, issue_id: int) -> None:
        """Close an existing issue."""
        pass


    def _request_data(self,
        method: str,
        url: str,
        payload: Optional[Dict[str, Any]] = None,
        headers: Optional[Dict[str, Any]] = None,
        timeout: int = 30,
        ):
        
        response = requests.request(
            method=method.upper(),
            url=url,
            headers=headers,
            json=payload,
            timeout=timeout,
        )

        response.raise_for_status()

        if response.content:
            return response.json()
        
        return response



    def system_request(self,
        method: str,
        endpoint: str,
        payload: Optional[Dict[str, Any]] = None,
        system_url: str = "https://pmt.example.com",
        api_key: str = "",
        timeout: int = 30,
    ) -> Dict[str, Any]:
        """
        Execute a generic request to PMT REST API.

        Parameters
        ----------
        method : str
            HTTP method: 'GET', 'POST', 'PUT', 'DELETE'
        endpoint : str
            API endpoint, e.g. '/issues.json'
        payload : dict, optional
            JSON payload sent in request body
        system_url : str
            Base URL
        api_key : str
            
            PMT API key
        timeout : int
            Request timeout in seconds

        Returns
        -------
        dict
            Parsed JSON response (if any)
        """

        url = f"{system_url.rstrip('/')}/{endpoint.lstrip('/')}"
        headers = {
            "Content-Type": "application/json",
            #"api-key": api_key,
        }

        response = self._request_data(
            method=method.upper(),
            url=url,
            headers=headers,
            json=payload,
            timeout=timeout,
        )


        return response



class CodeRepository(Project):
    pass

#1222
class Issue(ABC):
    """
    Abstract base class that represents an issue in an issue-tracking system.
    """

    def __init__(
        self,
        obj=None,
        goal=None,
        module=None,
        no=None,
        assignees=None,
        done=False,
        type='help',
        *args,
        **kwargs,
    ):
        self._obj = obj
        self._module = module
        self._issue_no = no
        self._assignees = assignees if assignees is not None else []
        self._done = done
        self._type = type
        self._goal = self.derive_title_from_docstring() if goal is None and obj is not None else goal

    #1230
    @classmethod
    def from_github(cls, issue_no, repository=None):
        """
        Creates an instance from a dynpy-generated GitHub issue.

        Parameters
        ----------
        issue_no : int
            Number of the issue to retrieve.
        repository : github.Repository.Repository
            PyGithub repository containing the issue.

        Returns
        -------
        Issue
            An instance of the calling class.

        Raises
        ------
        ValueError
            If no repository is provided or the title has an unsupported format.
        """
        import importlib
        import re

        if repository is None:
            raise ValueError("A GitHub repository must be provided.")

        issue = repository.get_issue(issue_no)
        match = re.fullmatch(
            r".+? of `(?P<target>[^`]+)` (?:class|method|property) "
            r"(?:that|która) (?P<goal>.+) \(defined in `(?P<module>[^`]+)` module\)",
            issue.title,
        )
        if match is None:
            raise ValueError(f"Unsupported issue title: {issue.title!r}")

        target = importlib.import_module(match.group("module"))
        for name in match.group("target").split("."):
            target = getattr(target, name)

        return cls(
            obj=target,
            goal=match.group("goal"),
            module=match.group("module"),
            no=issue.number,
            assignees=[assignee.login for assignee in issue.assignees],
            done=issue.state == "closed",
        )

    #1227
    def publish_on_github(self, repository, labels=None):
        """
        Publishes a new issue on GitHub.

        Parameters
        ----------
        repository : github.Repository.Repository
            PyGithub repository in which to create the issue.
        labels : list of str, optional
            Additional labels for the issue.

        Returns
        -------
        Issue
            An instance of the calling class with the new issue number.

        Notes
        -----
        The calling class must provide ``_default_labels``, ``get_issue_dict``,
        and ``closing_comment_text``.
        """
        labels = self._default_labels + (labels if labels is not None else [])
        issue_labels = [repository.get_label(label) for label in labels]
        assignees = self._assignees

        issue_help = repository.create_issue(
            **self.get_issue_dict(), labels=issue_labels, assignees=assignees
        )
        issue_help.create_comment(self.closing_comment_text)

        cls = self.__class__
        return cls(
            obj=self._obj,
            goal=self._goal,
            module=self._module,
            no=issue_help.number,
            assignees=assignees,
            type=self._type,
        )

    #1229
    def update_on_github(self, issue_no, repository=None):
        """
        Updates an existing issue in the GitHub system.

        Parameters
        ----------
        issue_no : int
            Number of the issue to update.
        repository : optional
            Github repository containing the issue; must be provided.

        Returns
        -------
        Issue
            An instance of the calling class representing the updated issue.

        Notes
        -----
        When changed, labels and assignees are replaced by this object's values.

        Raises
        ------
        ValueError
            If no repository is provided.
        """
        if repository is None:
            raise ValueError("A GitHub repository must be provided.")

        issue = repository.get_issue(issue_no)
        issue_data = self.get_issue_dict()
        labels = [repository.get_label(label) for label in self._default_labels]
        desired_label_names = {label.name for label in labels}
        current_label_names = {label.name for label in issue.labels}
        desired_assignees = set(self._assignees)
        current_assignees = {assignee.login for assignee in issue.assignees}

        updates = {}
        for field in ("title", "body"):
            if getattr(issue, field) != issue_data[field]:
                updates[field] = issue_data[field]

        if current_label_names != desired_label_names:
            updates["labels"] = [label.name for label in labels]

        if current_assignees != desired_assignees:
            updates["assignees"] = self._assignees

        if updates:
            issue.edit(**updates)

        cls = self.__class__
        return cls(
            obj=self._obj,
            goal=self._goal,
            module=self._module,
            no=issue.number,
            assignees=self._assignees,
            done=issue.state == "closed",
            type=self._type,
        )

    #1228
    def derive_title_from_docstring(self) -> str:
        """
        Extracts the title of the issue from its docstring.

        Returns
        -------
        str
            The first line of the docstring, or an empty string if no docstring is present.
        """
        import inspect
        import re

        docstring = inspect.getdoc(self._obj)
        if not docstring:
            raise ValueError(f"{self._obj!r} has no docstring")

        first_line = docstring.splitlines()[0].strip()
        parts = re.split(r"\bthat\b", first_line, maxsplit=1, flags=re.IGNORECASE)
        goal = parts[1].strip() if len(parts) > 1 else first_line
        goal = goal.rstrip(".").strip()

        if not goal:
            raise ValueError(f"{self._obj!r} has no usable docstring summary")

        return goal[0].lower() + goal[1:]

        


class IssueEntry(ABC):
    """
    Abstract base class representing a generic entry within an issue.
    This serves as a common type for polymorphic behavior.
    """
    pass

class Comment(IssueEntry):
    """
    Represents a textual comment added to an issue.
    """
    def __init__(self, content: str, author: str):
        self.content = content
        self.author = author

class Note(IssueEntry):
    """
    Represents a journal note, which may include internal observations or updates.
    """
    def __init__(self, text: str, is_private: bool = False):
        self.text = text
        self.is_private = is_private

class TimeEntry(IssueEntry):
    _api_endpoint = "/time_entries.json"
    _project_mgr = Project
    
    """
    Represents a log of time spent working on a specific task.

    Example:
        >>> entry = TimeEntry(
        ...     issue_id=1234,
        ...     spent_on="2026-04-26",
        ...     hours=3.5,
        ...     comments="Time spent on implementing TimeEntry class",
        ...     activity_id=9,
        ...     user_id=12,
        ...     api_key=api_key,
        ... )
        
        >>> result = entry.create()
        >>> isinstance(result, dict)
        True

    
    """

    def __init__(
        self,
        issue_id: int,
        spent_on: str,
        hours: float,
        comments: str,
        user_id: int,
        activity_type: int = 9,
        api_key = None,
    ):
        self._issue_id = issue_id
        self._spent_on = spent_on
        self._hours = hours
        self._comments = comments
        self._activity_type = activity_type
        self._user_id = user_id
        self._url = f"{self._project_mgr._project_url.rstrip('/')}{self._api_endpoint}"
        
        if api_key is not None:
            self._api_key = api_key
        else:
            self._api_key = self._project_mgr._api_key
        

    def to_payload(self) -> dict:
        """
        Creates a payload for further processing, e.g. for creating a time entry in PMT system.
        """
        return {
            "time_entry": {
                "issue_id": self._issue_id,
                "spent_on": self._spent_on,
                "hours": self._hours,
                "comments": self._comments,
                "activity_id": self._activity_type,
                "user_id": self._user_id,
            }
        }

    def create(self) -> dict:
        """
        Creates a time entry in the backend system using the provided data.
        """
        url = self._url

        proj_mgr =  self._project_mgr("",api_key=self._api_key)

        return proj_mgr._request_data(
            "POST",
            url,
            payload=self.to_payload()
        )

class Commit:
    def __init__(self, commit_id, issue_id):
        self.commit_id = commit_id
        self.issue_id = issue_id

#1224
class ChangeSet(Commit):
    """
    Change set that represents set of changes for a commit related to an issue.

    Parameters
    ----------
    obj : object
        Python object changed by the commit, for example a function or class.
    goal : str
        Short description of what the change achieves.
    issue_id : int
        Identifier of the related issue.
    commit_type : {"prototype", "implementation", "development"}, optional
        Determines the commit title and message prefix.

    Example
    -------
    >>> from dynpy.management.projects import ChangeSet
    >>> change = ChangeSet(ChangeSet._get_title, "generate a commit title", 123)
    >>> change._get_title()
    """

    _prefixes = {
        "prototype": "Implementation of prototype of",
        "implementation": "Implementation of",
        "development": "Development of",
    }

    _actions = {
        "prototype": "prototype added",
        "implementation": "implemented",
        "development": "improved",
    }

    def __init__(self, obj, goal, issue_id, commit_type="prototype"):
        if commit_type not in self._prefixes:
            raise ValueError(f"Unsupported commit type: {commit_type!r}")

        super().__init__(commit_id=None, issue_id=issue_id)
        self.obj = obj
        self.goal = goal
        self.commit_type = commit_type

    def _get_title(self):
        """Generate a title for the proposed commit."""
        from ..utilities.tools import ObjectDescription

        info = ObjectDescription(self.obj).description_dict
        return (
            f"{self._prefixes[self.commit_type]} "
            f"`{info['qualified_name']}` {info['type']} that {self.goal} "
            f"(within #{self.issue_id} issue)"
        )

    def _get_message(self):
        """Generate a proposed message without inspecting staged changes."""
        from pathlib import Path
        from git import Repo
        from ..utilities.tools import ObjectDescription

        info = ObjectDescription(self.obj).description_dict
        if info["file"] is None:
            reason = info["unavailable"].get("file", "unknown reason")
            raise ValueError(f"Source file unavailable: {reason}")

        source = Path(info["file"]).resolve()
        repo = Repo(source.parent, search_parent_directories=True)
        path = source.relative_to(Path(repo.working_tree_dir).resolve()).as_posix()

        return (
            f"{self._get_title()}\n\nProposed change:\n"
            f"\t{path} - `{info['qualified_name']}` "
            f"{info['type']} {self._actions[self.commit_type]}."
        )
